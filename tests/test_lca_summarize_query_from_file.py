"""Test `sourmash lca summarize --query-from-file` (issue #1451).

This is the `--query` test of `test_lca.py::test_single_summarize`, with the
signature path passed through a file instead of on the command line.
"""

import sourmash_tst_utils as utils


def test_single_summarize_query_from_file(runtmp):
    db1 = utils.get_test_data("lca/delmont-1.lca.json")
    input_sig = utils.get_test_data("lca/TARA_ASE_MAG_00031.sig")

    query_list = runtmp.output("query.list")
    with open(query_list, "w") as fp:
        print(input_sig, file=fp)

    cmd = ["lca", "summarize", "--db", db1, "--query-from-file", query_list]
    runtmp.sourmash(*cmd)

    print(cmd)
    print(runtmp.last_result.out)
    print(runtmp.last_result.err)

    assert "loaded 1 signatures from 1 files total." in runtmp.last_result.err
    assert (
        "100.0%   200   Bacteria;Proteobacteria;Gammaproteobacteria;Alteromonadales"
        in runtmp.last_result.out
    )
    assert input_sig in runtmp.last_result.out
