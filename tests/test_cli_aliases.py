"""Check command dispatch without running any command handlers."""

import pytest

import sourmash
import sourmash_tst_utils as utils


@pytest.mark.parametrize(
    "argv, target",
    [
        (["sketch", "nt"], sourmash.cli.sketch.dna),
        (["sketch", "nucleotide"], sourmash.cli.sketch.dna),
        (["taxonomy", "annotate", "-t", "tax.csv"], sourmash.cli.tax.annotate),
        (["tax", "classify", "-t", "tax.csv"], sourmash.cli.tax.genome),
        (["taxonomy", "classify", "-t", "tax.csv"], sourmash.cli.tax.genome),
        (["lca", "compare", "a.csv", "b.csv"], sourmash.cli.lca.compare_csv),
    ],
)
def test_cli_alias_dispatch(monkeypatch, argv, target):
    # Help exits during parsing, before the command handler is looked up.
    calls = []

    def record(args):
        calls.append([args.cmd, args.subcmd])

    monkeypatch.setattr(target, "main", record)
    utils.runscript("sourmash", argv)
    assert calls == [argv[:2]]
