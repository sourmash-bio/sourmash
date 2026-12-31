use std::cmp::max;
use std::collections::HashSet;
use std::hash::{BuildHasher, BuildHasherDefault};
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, RwLock};

use byteorder::{LittleEndian, WriteBytesExt};
use log::{info, trace};
use rayon::prelude::*;
use rocksdb::MergeOperands;

use crate::HashIntoType;
use crate::Result;
use crate::collection::{Collection, CollectionSet};
use crate::encodings::{Color, Idx};
use crate::index::revindex::{
    self as module, CounterGather, DatasetPicklist, Datasets, DbStats, QueryColors, RevIndex,
    RevIndexOps, stats_for_cf,
};
use crate::index::{GatherResult, SigCounter, calculate_gather_stats};
use crate::manifest::Manifest;
use crate::prelude::*;
use crate::sketch::Sketch;
use crate::sketch::minhash::KmerMinHash;
use crate::storage::{
    InnerStorage, RocksDBStorage, Storage, StorageError,
    rocksdb::{ALL_CFS, DB, HASHES, METADATA, cf_descriptors, db_options},
};

const DB_VERSION: u8 = 1;

// DB metadata saved in the METADATA column family
const MANIFEST: &str = "manifest";
const STORAGE_SPEC: &str = "storage_spec";
const VERSION: &str = "version";
const PROCESSED: &str = "processed";

fn compute_color(idxs: &Datasets) -> Color {
    let s = BuildHasherDefault::<crate::encodings::Xxh3Hash128>::default();
    s.hash_one(idxs)
}

#[derive(Clone)]
pub struct DiskRevIndex {
    location: String,
    db: Arc<DB>,
    collection: Arc<CollectionSet>,
    processed: Arc<RwLock<Datasets>>,
}

pub(crate) fn merge_datasets(
    _: &[u8],
    existing_val: Option<&[u8]>,
    operands: &MergeOperands,
) -> Option<Vec<u8>> {
    let mut datasets = match existing_val {
        Some(val) => Datasets::from_slice(val).ok()?,
        None => Default::default(),
    };

    for op in operands {
        let new_vals = Datasets::from_slice(op).ok()?;
        datasets.union(new_vals);
    }
    // TODO: optimization! if nothing changed, skip as_bytes()
    datasets.as_bytes()
}

impl DiskRevIndex {
    pub fn create(path: &Path, collection: CollectionSet) -> Result<module::RevIndex> {
        let mut opts = db_options();
        opts.create_if_missing(true);
        opts.create_missing_column_families(true);

        // prepare column family descriptors
        let cfs = cf_descriptors();

        let db = Arc::new(DB::open_cf_descriptors(&opts, path, cfs).unwrap());

        let collection = Arc::new(collection);
        let processed = Arc::new(RwLock::new(Self::load_processed(
            db.clone(),
            collection.clone(),
            true,
        )?));

        let mut index = Self {
            location: String::from(path.to_str().expect("cannot extract path")),
            db,
            collection,
            processed,
        };

        let processed_sigs = index.index_datasets(&[]);

        index.save_collection().expect("Error saving collection");

        info!("Compact SSTs");
        index.compact();
        info!("Done! Processed {} reference sigs", processed_sigs);

        Ok(module::RevIndex::Disk(index))
    }

    pub fn open<P: AsRef<Path>>(
        path: P,
        read_only: bool,
        storage_spec: Option<&str>,
    ) -> Result<module::RevIndex> {
        let mut opts = db_options();
        opts.create_if_missing(true);
        opts.create_missing_column_families(true);

        // prepare column family descriptors
        let cfs = cf_descriptors();

        let db = if read_only {
            Arc::new(DB::open_cf_descriptors_read_only(
                &opts,
                path.as_ref(),
                cfs,
                false,
            )?)
        } else {
            Arc::new(DB::open_cf_descriptors(&opts, path.as_ref(), cfs)?)
        };

        let collection = Arc::new(Self::load_collection_from_rocksdb(
            db.clone(),
            storage_spec,
        )?);

        let processed = Arc::new(RwLock::new(Self::load_processed(
            db.clone(),
            collection.clone(),
            false,
        )?));

        Ok(module::RevIndex::Disk(Self {
            location: String::from(path.as_ref().to_str().expect("cannot extract path")),
            db,
            collection,
            processed,
        }))
    }

    /// Access to the DB is unsafe because RocksDB allows writing with
    /// a regular Arc<DB> handle; it doesn't have to be mut.
    ///
    /// # Safety
    ///
    /// this is a escape hatch, avoid modifying the database and only use
    /// as last resort.
    pub unsafe fn db(&self) -> Arc<DB> {
        self.db.clone()
    }

    pub fn repair<P: AsRef<Path>>(path: P, storage_spec: Option<&str>) -> Result<()> {
        /* TODO: need the repair_cf variant, not available in rocksdb-rust yet
            let opts = db_options();

            DB::repair_cf(&opts, path).unwrap()
        */

        let db = Self::open(path.as_ref(), false, storage_spec)?;
        if let RevIndex::Disk(mut db) = db {
            // iterate over all sigs to reconstruct values for each failing hash

            // try to parse all values, in case any error is found
            // record what is the key (hash)
            info!("Iterating over DB to collect failing hashes");
            let stats = stats_for_cf(db.db.clone(), HASHES, db.collection.len(), true, false)?;

            // pre-allocate a {hash, datasets} map to populate later
            let failed_hashes = dashmap::DashMap::<HashIntoType, Datasets>::from_iter(
                stats
                    .failed_keys
                    .into_iter()
                    .map(|h| (h, Datasets::new(&[]))),
            );

            info!("{} failed hashes to process", failed_hashes.len());

            // iterate over all sigs to count their hashes,
            // and to reconstruct values for each failing hash
            info!("Iterating over all sigs to reconstruct dataset lists");

            let processed_sigs = AtomicUsize::new(0);

            let counts = db
                .collection()
                .par_iter()
                .map(|(dataset_id, _)| -> Result<usize> {
                    let all_hashes = db.load_hashes(dataset_id)?;
                    let count = all_hashes
                        .inspect(|hash| {
                            failed_hashes
                                .entry(*hash)
                                .and_modify(|v| v.union(Datasets::new(&[dataset_id])));
                        })
                        .count();

                    let i = processed_sigs.fetch_add(1, Ordering::SeqCst);
                    if i % 1000 == 0 {
                        info!("Processed {} reference sigs", i);
                    }

                    Ok(count)
                })
                .collect::<Result<Vec<_>>>()?;

            Arc::make_mut(&mut db.collection).set_n_hashes(&counts);
            db.save_manifest()?;

            if failed_hashes.is_empty() {
                info!("No failed hashes found, finishing");
                return db.flush();
            }

            let cf_hashes = db.db.cf_handle(HASHES).unwrap();

            // iterate over failed hashes and update values in the DB
            info!(
                "Updating values in DB for {} failed hashes",
                failed_hashes.len()
            );

            let processed_hashes = AtomicUsize::new(0);

            failed_hashes
                .into_par_iter()
                .try_for_each(|(hash, value)| -> Result<()> {
                    let mut hash_bytes = [0u8; 8];
                    (&mut hash_bytes[..]).write_u64::<LittleEndian>(hash)?;
                    if let Some(v) = value.as_bytes() {
                        db.db.put_cf(&cf_hashes, &hash_bytes[..], v)?;
                    };

                    let i = processed_hashes.fetch_add(1, Ordering::SeqCst);
                    if i % 1000 == 0 {
                        info!("Processed {} failed hashes", i);
                    }
                    Ok(())
                })?;

            info!("Triggering compaction");
            db.compact();
            db.flush()?;
        }

        Ok(())
    }

    fn load_processed(
        db: Arc<DB>,
        collection: Arc<CollectionSet>,
        assume_empty: bool,
    ) -> Result<Datasets> {
        let cf_metadata = db.cf_handle(METADATA).unwrap();
        if let Some(rdr) = db.get_pinned_cf(&cf_metadata, PROCESSED)? {
            // convert rdr to Datasets
            Datasets::from_slice(&rdr)
        } else if assume_empty {
            Ok(Datasets::default())
        } else {
            let all_datasets: Vec<_> = (0..collection.manifest().len()).map(|v| v as Idx).collect();
            Ok(Datasets::new(&all_datasets))
        }
    }

    fn load_collection_from_rocksdb(
        db: Arc<DB>,
        storage_spec: Option<&str>,
    ) -> Result<CollectionSet> {
        let cf_metadata = db.cf_handle(METADATA).unwrap();

        let Some(rdr) = db.get_cf(&cf_metadata, VERSION)? else {
            return Err(StorageError::MissingIndexVersion(db.path().display().to_string()).into());
        };
        if rdr.first() != Some(&DB_VERSION) {
            return Err(StorageError::UnsupportedIndexVersion {
                found: rdr.first().copied().unwrap_or_default(),
                supported: &[DB_VERSION],
            }
            .into());
        }

        let rdr = db
            .get_cf(&cf_metadata, MANIFEST)?
            .ok_or_else(|| StorageError::MissingIndexManifest(db.path().display().to_string()))?;
        let manifest = Manifest::from_reader(&rdr[..])?;

        let spec = match storage_spec {
            Some(spec) => spec.into(),
            None => {
                let db_spec = db.get_cf(&cf_metadata, STORAGE_SPEC)?;
                String::from_utf8(db_spec.unwrap()).map_err(|e| e.utf8_error())?
            }
        };

        let storage = if spec == "rocksdb://" {
            InnerStorage::new(RocksDBStorage::from_db(db.clone()))
        } else {
            InnerStorage::from_spec(spec)?
        };

        Collection::new(manifest, storage).try_into()
    }

    fn save_manifest(&self) -> Result<()> {
        let cf_metadata = self.db.cf_handle(METADATA).unwrap();

        // write manifest
        let mut wtr = vec![];
        {
            self.collection.manifest().to_writer(&mut wtr)?;
        }
        self.db.put_cf(&cf_metadata, MANIFEST, &wtr[..])?;

        Ok(())
    }

    fn save_collection(&self) -> Result<()> {
        let cf_metadata = self.db.cf_handle(METADATA).unwrap();

        // save DB version
        // TODO: probably should go together with a more general
        //       saving procedure used in create/update
        self.db.put_cf(&cf_metadata, VERSION, [DB_VERSION])?;

        self.save_manifest()?;

        // write storage spec
        let spec = self.collection.storage().spec();

        // TODO: check if spec if memstorage, would probably have to
        // save into rocksdb in that case!

        self.db.put_cf(&cf_metadata, STORAGE_SPEC, spec)?;

        Ok(())
    }

    fn load_hashes(&self, dataset_id: Idx) -> Result<impl Iterator<Item = HashIntoType>> {
        let search_sig = self.collection.sig_for_dataset(dataset_id)?;
        let search_mh = &search_sig.sketches()[0];

        let hashes = match search_mh {
            Sketch::MinHash(mh) => mh.mins(),
            Sketch::LargeMinHash(mh) => mh.mins(),
            _ => unimplemented!(),
        };

        Ok(hashes.into_iter())
    }

    /// Index the datasets that are not processed yet, and set `n_hashes` of each record.
    /// Processed datasets use `stored_counts`, or load the sketch if it has no count for them.
    fn index_datasets(&mut self, stored_counts: &[usize]) -> usize {
        let processed_sigs = AtomicUsize::new(0);

        let counts: Vec<_> = self
            .collection
            .par_iter()
            .map(|(dataset_id, _)| {
                // check if this dataset_id was processed already
                // call map_hashes_colors only if not already processed
                if self.processed.read().unwrap().contains(&dataset_id) {
                    return match stored_counts.get(dataset_id as usize) {
                        Some(count) => *count,
                        None => self.load_hashes(dataset_id).unwrap().count(),
                    };
                }

                let i = processed_sigs.fetch_add(1, Ordering::SeqCst);
                if i % 1000 == 0 {
                    info!("Processed {} reference sigs", i);
                }

                let count = self.map_hashes_colors(dataset_id as Idx);

                // if cached in a new field in the RevIndex,
                // then update the cache too

                self.processed.write().unwrap().extend([dataset_id]);
                count
            })
            .collect();

        Arc::make_mut(&mut self.collection).set_n_hashes(&counts);
        processed_sigs.into_inner()
    }

    /// Add the hashes of a dataset to the index, and return how many it has.
    fn map_hashes_colors(&self, dataset_id: Idx) -> usize {
        let colors = Datasets::new(&[dataset_id]).as_bytes().unwrap();

        let cf_hashes = self.db.cf_handle(HASHES).unwrap();

        let hashes = self.load_hashes(dataset_id).unwrap();

        let mut count = 0;
        let mut hash_bytes = [0u8; 8];
        for hash in hashes {
            (&mut hash_bytes[..])
                .write_u64::<LittleEndian>(hash)
                .expect("error writing bytes");
            self.db
                .merge_cf(&cf_hashes, &hash_bytes[..], colors.as_slice())
                .expect("error merging");
            count += 1;
        }

        // finished processing this dataset,
        // do a merge_cf in the PROCESSED key in metadata
        // to account for that.
        let cf_metadata = self.db.cf_handle(METADATA).unwrap();
        self.db
            .merge_cf(&cf_metadata, PROCESSED, colors.as_slice())
            .expect("error merging");

        count
    }
}

impl RevIndexOps for DiskRevIndex {
    fn location(&self) -> &str {
        self.location.as_str()
    }

    fn counter_for_query(
        &self,
        query: &KmerMinHash,
        picklist: Option<DatasetPicklist>,
    ) -> Result<SigCounter> {
        info!("Collecting hashes");
        let cf_hashes = self.db.cf_handle(HASHES).unwrap();
        let hashes_iter = query.iter_mins().map(|hash| {
            let mut v = vec![0_u8; 8];
            (&mut v[..])
                .write_u64::<LittleEndian>(*hash)
                .expect("error writing bytes");
            (&cf_hashes, v)
        });

        info!("Multi get");
        Ok(self
            .db
            .multi_get_cf(hashes_iter)
            .into_iter()
            .filter_map(|r| r.transpose())
            .map(|raw_datasets| {
                let new_vals = Datasets::from_slice(&raw_datasets?)?
                    .ensure_in_manifest(self.collection.len())?;

                // filter against picklist if need be.
                if let Some(pl) = &picklist {
                    let new_vals: HashSet<_> = new_vals
                        .into_iter()
                        .filter(|&i| pl.dataset_ids.contains(&i))
                        .collect();
                    Ok(new_vals.into_iter().collect::<Vec<u32>>())
                } else {
                    Ok(new_vals.into_iter().collect::<Vec<u32>>())
                }
            })
            .collect::<Result<Vec<_>>>()?
            .into_iter()
            .flatten()
            .collect())
    }

    fn prepare_gather_counters(
        &self,
        query: &KmerMinHash,
        picklist: Option<DatasetPicklist>,
    ) -> Result<CounterGather> {
        let cf_hashes = self.db.cf_handle(HASHES).unwrap();
        let hashes_iter = query.iter_mins().map(|hash| {
            let mut v = vec![0_u8; 8];
            (&mut v[..])
                .write_u64::<LittleEndian>(*hash)
                .expect("error writing bytes");
            (&cf_hashes, v)
        });

        /*
         build a HashToColors for query,
         and a QueryColors (Color -> Datasets) mapping.
         Loading Datasets from rocksdb for every hash takes too long.
        */
        let mut query_colors: QueryColors = Default::default();
        let mut counter: SigCounter = Default::default();

        let values = self
            .db
            .multi_get_cf(hashes_iter)
            .into_iter()
            .collect::<std::result::Result<Vec<_>, _>>()?;

        info!("Building hash_to_color and query_colors");
        let hash_to_color = query
            .iter_mins()
            .zip(values)
            .filter_map(|(k, raw)| {
                if let Some(r) = raw {
                    let mut new_vals = match Datasets::from_slice(&r)
                        .and_then(|v| v.ensure_in_manifest(self.collection.len()))
                    {
                        Ok(v) => v,
                        Err(e) => return Some(Err(e)),
                    };

                    // filter by picklist?
                    if let Some(pl) = &picklist {
                        let val_set: Vec<Idx> = new_vals
                            .into_iter()
                            .filter(|&i| pl.dataset_ids.contains(&i))
                            .collect();
                        new_vals = Datasets::new(&val_set[..]);
                    }

                    if !new_vals.is_empty() {
                        let color = compute_color(&new_vals);
                        query_colors
                            .entry(color)
                            .or_insert_with(|| new_vals.clone());
                        counter.update(new_vals);
                        Some(Ok((*k, color)))
                    } else {
                        None
                    }
                } else {
                    None
                }
            })
            .collect::<Result<_>>()?;

        Ok(CounterGather {
            counter,
            query_colors,
            hash_to_color,
        })
    }

    fn gather(
        &self,
        mut cg: CounterGather,
        threshold: usize,
        orig_query: &KmerMinHash,
        selection: Option<Selection>,
    ) -> Result<Vec<GatherResult>> {
        let match_size = usize::MAX;
        let mut matches = vec![];
        let mut query = orig_query.clone();
        let mut sum_weighted_found = 0;
        let _selection = selection.unwrap_or_else(|| self.collection.selection());
        let total_weighted_hashes = orig_query.sum_abunds();

        // or set this with user --track-abundance?
        let calc_abund_stats = orig_query.track_abundance();

        // todo: let user pass these options in
        let calc_ani_ci = false;
        let ani_confidence_interval_fraction = None;

        while match_size > threshold && !cg.is_empty() {
            trace!("counter len: {}", cg.len());
            trace!("match size: {}", match_size);

            let result = cg.peek(threshold);
            if result.is_none() {
                break;
            }
            let (dataset_id, match_size) = result.unwrap();

            let match_sig = self.collection.sig_for_dataset(dataset_id)?;
            let match_mh = match_sig.minhash().unwrap().clone();

            // make downsampled minhashes
            let max_scaled = max(match_mh.scaled(), query.scaled());

            let match_mh = match_mh
                .downsample_scaled(max_scaled)
                .expect("cannot downsample match");

            // repeatedly downsample query, then copy it
            // => calculate_gather_stats
            query = query
                .downsample_scaled(max_scaled)
                .expect("cannot downsample query");
            let query_mh = query.clone();

            // just calculate essentials here
            let gather_result_rank = matches.len() as u32;

            // grab the specific intersection:
            // Calculate stats
            let (gather_result, isect) = calculate_gather_stats(
                orig_query,
                query_mh,
                match_sig,
                match_size,
                gather_result_rank,
                sum_weighted_found,
                total_weighted_hashes,
                calc_abund_stats,
                calc_ani_ci,
                ani_confidence_interval_fraction,
            )
            .expect("could not calculate gather stats");

            // use intersection from calc_gather_stats to make a KmerMinHash.
            let mut isect_mh = match_mh.clone();
            isect_mh.clear();
            isect_mh.add_many(&isect.0)?;

            // keep track of the sum weighted found
            sum_weighted_found = gather_result.sum_weighted_found();
            matches.push(gather_result);

            trace!("Preparing counter for next round");
            // Prepare counter for finding the next match by decrementing
            // all hashes found in the current match in other datasets
            // TODO: not used at the moment, so just skip.
            query.remove_from(&isect_mh)?;

            cg.consume(&isect_mh);
        }
        Ok(matches)
    }

    fn update(mut self, mut collection: CollectionSet) -> Result<module::RevIndex> {
        // A selection keeps the original counts, so give it the stored ones before the check.
        let stored_counts: Vec<_> = self.collection.iter().map(|(_, r)| *r.n_hashes()).collect();
        collection.set_n_hashes(&stored_counts);

        // TODO: verify new collection manifest is a superset of current one,
        //       and the initial chunk is the same
        self.collection.check_superset(&collection)?;
        info!("sigs in the original index: {}", self.collection.len());

        self.collection = Arc::new(collection);
        info!(
            "sigs in the new index once finished: {}",
            self.collection.len()
        );

        info!(
            "sigs left to process: {}",
            self.collection.len() - self.processed.read().unwrap().len()
        );

        // process the remainder
        let processed_sigs = self.index_datasets(&stored_counts);

        self.save_collection().expect("Error saving collection");

        info!("Compact SSTs");
        self.compact();

        info!("Processed additional {} reference sigs", processed_sigs);

        Ok(module::RevIndex::Disk(self))
    }

    fn check(&self, quick: bool) -> Result<DbStats> {
        stats_for_cf(self.db.clone(), HASHES, self.collection.len(), true, quick)
    }

    fn compact(&self) {
        for cf_name in ALL_CFS {
            let cf = self.db.cf_handle(cf_name).unwrap();
            self.db.compact_range_cf(&cf, None::<&[u8]>, None::<&[u8]>)
        }
    }

    fn flush(&self) -> Result<()> {
        self.db.flush_wal(true)?;

        for cf_name in ALL_CFS {
            let cf = self.db.cf_handle(cf_name).unwrap();
            self.db.flush_cf(&cf)?;
        }

        Ok(())
    }

    fn collection(&self) -> &CollectionSet {
        &self.collection
    }

    fn internalize_storage(&mut self) -> Result<()> {
        // check if collection is already internal, if so return
        if self.collection.storage().spec() == "rocksdb://" {
            return Ok(());
        }

        // build new rocksdb storage from db
        let new_storage = RocksDBStorage::from_db(self.db.clone());

        // use manifest to copy from current storage to new one
        self.collection()
            .par_iter()
            .try_for_each(|(_, record)| -> Result<()> {
                let path = record.internal_location().as_str();
                let sig_data = self.collection.storage().load(path).unwrap();
                new_storage.save(path, &sig_data)?;
                Ok(())
            })?;

        // Replace storage for collection.
        // Using unchecked version because we just used the manifest
        // above to make sure the storage is still consistent
        unsafe {
            if let Some(v) = Arc::get_mut(&mut self.collection) {
                v.set_storage_unchecked(InnerStorage::new(new_storage))
            }
        }

        // write storage spec
        let cf_metadata = self.db.cf_handle(METADATA).unwrap();
        let spec = "rocksdb://";
        self.db.put_cf(&cf_metadata, STORAGE_SPEC, spec)?;

        Ok(())
    }

    fn convert(&self, _output_db: module::RevIndex) -> Result<()> {
        todo!()
        /*
        if let RevIndex::Color(db) = output_db {
            let other_db = db.db;

            let cf_hashes = self.db.cf_handle(HASHES).unwrap();

            info!("start converting colors");
            let mut color_bytes = [0u8; 8];
            let iter = self
                .db
                .iterator_cf(&cf_hashes, rocksdb::IteratorMode::Start);
            for (key, value) in iter {
                let datasets = Datasets::from_slice(&value).unwrap();
                let new_idx: Vec<_> = datasets.into_iter().collect();
                let new_color = Colors::update(other_db.clone(), None, new_idx.as_slice()).unwrap();

                (&mut color_bytes[..])
                    .write_u64::<LittleEndian>(new_color)
                    .expect("error writing bytes");
                other_db
                    .put_cf(&cf_hashes, &key[..], &color_bytes[..])
                    .unwrap();
            }
            info!("finished converting colors");

            info!("copying sigs to output");
            let cf_sigs = self.db.cf_handle(SIGS).unwrap();
            let iter = self.db.iterator_cf(&cf_sigs, rocksdb::IteratorMode::Start);
            for (key, value) in iter {
                other_db.put_cf(&cf_sigs, &key[..], &value[..]).unwrap();
            }
            info!("finished copying sigs to output");

            Ok(())
        } else {
            todo!()
        }
        */
    }
    fn find_signatures(
        &self,
        query_mh: &KmerMinHash,
        threshold: f64,
        picklist: Option<DatasetPicklist>,
    ) -> Result<Vec<(f64, Signature, String)>> {
        // do search
        let counter = self.counter_for_query(query_mh, picklist)?;

        // retrieve/convert matches. I don't think there's a simple way to
        // truncate this without going through all the matches, so it's
        // potentially (much) more expensive than prefetch.
        let filename = self.location();
        let results: Vec<(f64, Signature, String)> = counter
            .most_common()
            .into_iter()
            .map(|(dataset_id, _size)| {
                let sig: Signature = self.collection().sig_for_dataset(dataset_id)?.into();

                let match_mh = sig.minhash().expect("cannot retrieve match");

                let f_match = if match_mh.scaled() != query_mh.scaled() {
                    let match_ds = match_mh
                        .clone()
                        .downsample_scaled(query_mh.scaled())
                        .expect("cannot downsample");
                    query_mh
                        .jaccard(&match_ds)
                        .expect("cannot calculate Jaccard")
                } else {
                    query_mh
                        .jaccard(match_mh)
                        .expect("cannot calculate Jaccard")
                };

                if f_match >= threshold {
                    Ok(Some((f_match, sig, filename.to_owned())))
                } else {
                    Ok(None)
                }
            })
            .filter_map(Result::transpose)
            .collect::<Result<_>>()?;

        Ok(results)
    }
}

#[cfg(test)]
mod tests {
    use camino::Utf8PathBuf as PathBuf;
    use tempfile::TempDir;

    use super::*;
    use crate::collection::Collection;
    use crate::index::revindex::{RevIndex, prepare_query};
    use crate::selection::Selection;

    fn gather_selection() -> Selection {
        Selection::builder().ksize(21).scaled(10000).build()
    }

    /// prepare a collection with the 12 gather test genomes
    fn gather_collection() -> Result<CollectionSet> {
        let mut basedir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        basedir.push("../../tests/test-data/gather/");
        let paths: Vec<PathBuf> = std::fs::read_dir(&basedir)?
            .map(|e| PathBuf::from_path_buf(e.unwrap().path()).unwrap())
            .filter(|p| p.as_str().ends_with("_genomic.fna.gz.sig"))
            .collect();
        Collection::from_paths(&paths)?
            .select(&gather_selection())?
            .try_into()
    }

    fn combined_query() -> Result<KmerMinHash> {
        let mut path = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        path.push("../../tests/test-data/gather/combined.sig");
        let sig = Signature::from_path(path)?.swap_remove(0);
        Ok(prepare_query(sig, &gather_selection()).expect("no matching sketch"))
    }

    /// Damage one byte in every 4 KiB of the data region of the largest SST.
    /// The index and the footer stay intact.
    fn damage_largest_sst(path: &Path) -> Result<()> {
        let largest = std::fs::read_dir(path)?
            .map(|e| e.unwrap().path())
            .filter(|p| p.extension().is_some_and(|x| x == "sst"))
            .max_by_key(|p| std::fs::metadata(p).unwrap().len())
            .expect("the index has an SST file");
        let mut bytes = std::fs::read(&largest)?;
        let data_end = bytes.len() * 8 / 10;
        for at in (100..data_end).step_by(4096) {
            bytes[at] ^= 0xFF;
        }
        std::fs::write(&largest, bytes)?;
        Ok(())
    }

    /// Build the three-genome index of `disk_revindex_index` at `path`.
    fn build_small_index(path: &Path) -> Result<()> {
        let mut basedir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        basedir.push("../../tests/test-data/scaled/");
        let siglist: Vec<_> = (10..=12)
            .map(|i| basedir.join(format!("genome-s{i}.fa.gz.sig")))
            .collect();
        let selection = Selection::builder().ksize(31).scaled(10000).build();
        let collection = Collection::from_paths(&siglist)?.select(&selection)?;
        RevIndex::create(path, collection.try_into()?)?;
        Ok(())
    }

    /// Open the index database without the RevIndex checks, and change it.
    fn change_db(path: &Path, change: impl FnOnce(&DB)) {
        let db = DB::open_cf_descriptors(&db_options(), path, cf_descriptors()).unwrap();
        change(&db);
    }

    /// The first `n` of two genomes, selected at a coarser scaled than the sketches have.
    fn downsampled(n: usize) -> Result<CollectionSet> {
        let basedir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/test-data");
        let paths = ["47.fa.sig", "63.fa.sig"].map(|name| basedir.join(name));
        let selection = Selection::builder().ksize(31).scaled(100_000).build();
        Collection::from_paths(&paths[..n])?
            .select(&selection)?
            .try_into()
    }

    fn n_hashes(index: &RevIndex) -> Vec<usize> {
        index
            .collection()
            .iter()
            .map(|(_, r)| *r.n_hashes())
            .collect()
    }

    /// Store the counts at the original scaled, as in indexes from sourmash core 0.24.
    fn store_original_counts(path: &Path, n: usize) {
        change_db(path, |db| {
            let mut manifest = vec![];
            downsampled(n)
                .unwrap()
                .manifest()
                .to_writer(&mut manifest)
                .unwrap();
            let cf = db.cf_handle(METADATA).unwrap();
            db.put_cf(&cf, MANIFEST, manifest).unwrap();
        });
    }

    #[test]
    fn create_counts_downsampled_hashes() -> Result<()> {
        let output = TempDir::new()?;
        let index = RevIndex::create(output.path(), downsampled(2)?)?;
        assert_eq!(n_hashes(&index), [41, 44]);
        drop(index);

        let index = RevIndex::open(output.path(), true, None)?;
        assert_eq!(n_hashes(&index), [41, 44]);
        Ok(())
    }

    #[test]
    fn resumed_create_counts_processed_datasets() -> Result<()> {
        let output = TempDir::new()?;
        drop(RevIndex::create(output.path(), downsampled(1)?)?);
        let index = RevIndex::create(output.path(), downsampled(2)?)?;
        assert_eq!(n_hashes(&index), [41, 44]);
        Ok(())
    }

    #[test]
    fn update_accepts_an_index_with_counted_hashes() -> Result<()> {
        let output = TempDir::new()?;
        let index = RevIndex::create(output.path(), downsampled(1)?)?.update(downsampled(2)?)?;
        assert_eq!(n_hashes(&index), [41, 44]);
        Ok(())
    }

    #[test]
    fn update_keeps_stored_counts_and_counts_added_datasets() -> Result<()> {
        let output = TempDir::new()?;
        drop(RevIndex::create(output.path(), downsampled(1)?)?);

        store_original_counts(output.path(), 1);

        let index = RevIndex::open(output.path(), false, None)?.update(downsampled(2)?)?;
        assert_eq!(n_hashes(&index), [5177, 44]);
        drop(index);

        let index = RevIndex::open(output.path(), true, None)?;
        assert_eq!(n_hashes(&index), [5177, 44]);
        Ok(())
    }

    #[test]
    fn repair_counts_the_hashes_of_an_index_without_damage() -> Result<()> {
        let output = TempDir::new()?;
        drop(RevIndex::create(output.path(), downsampled(2)?)?);
        store_original_counts(output.path(), 2);
        assert_eq!(
            n_hashes(&RevIndex::open(output.path(), true, None)?),
            [5177, 5238]
        );

        DiskRevIndex::repair(output.path(), None)?;
        assert_eq!(
            n_hashes(&RevIndex::open(output.path(), true, None)?),
            [41, 44]
        );
        Ok(())
    }

    #[test]
    fn repair_keeps_the_spec_of_internal_storage() -> Result<()> {
        let output = TempDir::new()?;
        let mut index = RevIndex::create(output.path(), downsampled(2)?)?;
        index.internalize_storage()?;
        drop(index);

        DiskRevIndex::repair(output.path(), None)?;
        change_db(output.path(), |db| {
            let cf = db.cf_handle(METADATA).unwrap();
            let spec = db.get_cf(&cf, STORAGE_SPEC).unwrap().unwrap();
            assert_eq!(String::from_utf8(spec).unwrap(), "rocksdb://");
        });
        assert_eq!(
            n_hashes(&RevIndex::open(output.path(), false, None)?),
            [41, 44]
        );
        Ok(())
    }

    #[test]
    fn disk_revindex_rejects_unknown_version() -> Result<()> {
        let output = TempDir::new()?;
        build_small_index(output.path())?;
        change_db(output.path(), |db| {
            let cf = db.cf_handle(METADATA).unwrap();
            db.put_cf(&cf, VERSION, [9u8]).unwrap();
        });
        let Err(err) = RevIndex::open(output.path(), true, None) else {
            panic!("an unknown version must not open");
        };
        assert!(
            err.to_string().contains("version 9 is not supported"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn disk_revindex_rejects_missing_version() -> Result<()> {
        let output = TempDir::new()?;
        build_small_index(output.path())?;
        change_db(output.path(), |db| {
            let cf = db.cf_handle(METADATA).unwrap();
            db.delete_cf(&cf, VERSION).unwrap();
        });
        let Err(err) = RevIndex::open(output.path(), true, None) else {
            panic!("an index without a version must not open");
        };
        assert!(err.to_string().contains("has no format version"), "{err}");
        Ok(())
    }

    #[test]
    fn open_refuses_an_index_without_a_manifest() -> Result<()> {
        let output = TempDir::new()?;
        build_small_index(output.path())?;
        change_db(output.path(), |db| {
            let cf = db.cf_handle(METADATA).unwrap();
            db.delete_cf(&cf, MANIFEST).unwrap();
        });
        for read_only in [true, false] {
            let Err(err) = RevIndex::open(output.path(), read_only, None) else {
                panic!("an index without a manifest must not open");
            };
            assert!(err.to_string().contains("manifest"), "{err}");
        }
        Ok(())
    }

    #[test]
    fn query_reports_a_damaged_block() -> Result<()> {
        let dir = TempDir::new()?;
        let path = dir.path().join("index");
        DiskRevIndex::create(path.as_path().try_into().unwrap(), gather_collection()?)?;
        damage_largest_sst(&path)?;

        let index = RevIndex::open(path.as_path(), true, None)?;
        let query = combined_query()?;
        assert!(index.counter_for_query(&query, None).is_err());
        assert!(index.prepare_gather_counters(&query, None).is_err());
        Ok(())
    }

    #[test]
    fn query_reports_a_value_that_does_not_decode() -> Result<()> {
        let dir = TempDir::new()?;
        let path = dir.path().join("index");
        let RevIndex::Disk(index) =
            DiskRevIndex::create(path.as_path().try_into().unwrap(), gather_collection()?)?
        else {
            panic!("create gives a disk index");
        };
        let query = combined_query()?;
        let cf = index.db.cf_handle(HASHES).unwrap();
        let key = query.mins()[0].to_le_bytes();
        assert!(
            index.db.get_cf(&cf, key)?.is_some(),
            "the query hash is in the index"
        );
        index.db.put_cf(&cf, key, [1u8, 2, 3])?;

        assert!(index.counter_for_query(&query, None).is_err());
        assert!(index.prepare_gather_counters(&query, None).is_err());
        Ok(())
    }

    #[test]
    fn merge_of_a_bad_value_gives_an_error() -> Result<()> {
        let dir = TempDir::new()?;
        let mut opts = db_options();
        opts.create_if_missing(true);
        opts.create_missing_column_families(true);
        let db = DB::open_cf_descriptors(&opts, dir.path(), cf_descriptors())?;
        let cf = db.cf_handle(HASHES).unwrap();
        db.put_cf(&cf, b"key", [1u8, 2, 3])?;
        db.merge_cf(&cf, b"key", Datasets::new(&[7]).as_bytes().unwrap())?;
        assert!(db.get_cf(&cf, b"key").is_err());
        Ok(())
    }

    #[test]
    fn queries_refuse_dataset_ids_past_the_manifest() -> Result<()> {
        let dir = TempDir::new()?;
        let path = dir.path().join("index");
        let RevIndex::Disk(index) =
            DiskRevIndex::create(path.as_path().try_into().unwrap(), gather_collection()?)?
        else {
            panic!("create gives a disk index");
        };
        let query = combined_query()?;

        let cf = index.db.cf_handle(HASHES).unwrap();
        let extra = Datasets::new(&[99]).as_bytes().unwrap();
        for item in index.db.iterator_cf(&cf, rocksdb::IteratorMode::Start) {
            let (key, _) = item?;
            index.db.merge_cf(&cf, key, &extra)?;
        }
        assert!(matches!(
            index.counter_for_query(&query, None),
            Err(crate::Error::Internal { .. })
        ));
        assert!(matches!(
            index.prepare_gather_counters(&query, None),
            Err(crate::Error::Internal { .. })
        ));
        Ok(())
    }

    #[test]
    fn flush_empties_every_memtable() -> Result<()> {
        let dir = TempDir::new()?;
        let path = dir.path().join("index");
        let RevIndex::Disk(mut index) =
            DiskRevIndex::create(path.as_path().try_into().unwrap(), gather_collection()?)?
        else {
            panic!("create gives a disk index");
        };
        index.internalize_storage()?;
        index.flush()?;
        for name in ALL_CFS {
            let cf = index.db.cf_handle(name).unwrap();
            let entries = index
                .db
                .property_int_value_cf(&cf, "rocksdb.num-entries-active-mem-table")?;
            assert_eq!(entries, Some(0), "{name} keeps memtable entries");
        }
        Ok(())
    }

    #[test]
    fn check_reports_a_damaged_block() -> Result<()> {
        let dir = TempDir::new()?;
        let path = dir.path().join("index");
        DiskRevIndex::create(path.as_path().try_into().unwrap(), gather_collection()?)?;
        damage_largest_sst(&path)?;

        let index = RevIndex::open(path.as_path(), true, None)?;
        for quick in [true, false] {
            assert!(index.check(quick).is_err());
        }
        Ok(())
    }
}
