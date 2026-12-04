"""The agreement summary of checks/verify_kappa.py must follow the files it reads.

scan_results.csv and results.md are parsed at run time; a changed or missing
stated value has to show up as "not confirmed" and change the exit status.
The tracked files are never modified: perturbed copies live in tmp_path.
"""
import verify_kappa as vk

CSV = vk.REPO / "scan_results.csv"
RES = vk.REPO / "results.md"


def exact_roots():
    return {label: vk.kappa_geometric(vk.gauge_factor(r, gauge))
            for label, r, gauge, *_ in vk.CASES}


def copy_with(tmp_path, src, old, new, name):
    text = src.read_text(encoding="utf-8")
    assert old in text
    out = tmp_path / name
    out.write_text(text.replace(old, new), encoding="utf-8")
    return out


def test_tracked_files_are_fully_confirmed():
    resd = vk.load_results_md(RES)
    assert len(resd) == 8
    assert resd["5x+1, SSI gauge"] == {"kappa_th": (2.764, 3), "kappa_emp": (2.434, 3)}
    assert resd["Canonical 3x+1, SSI gauge"] == {"kappa_th": None, "kappa_emp": None}
    assert vk.compare_exact(exact_roots(), vk.load_csv(CSV), resd) == []


def test_perturbed_csv_value_is_not_confirmed(tmp_path):
    bad_csv = copy_with(tmp_path, CSV, "2.7635", "2.7935", "scan_results.csv")
    bad = vk.compare_exact(exact_roots(), vk.load_csv(bad_csv), vk.load_results_md(RES))
    assert len(bad) == 1
    assert "5x+1, SSI gauge" in bad[0] and "scan_results.csv" in bad[0] and "2.7935" in bad[0]


def test_missing_csv_row_is_not_confirmed(tmp_path):
    lines = [ln for ln in CSV.read_text().splitlines() if not ln.startswith("7x+1")]
    bad_csv = tmp_path / "scan_results.csv"
    bad_csv.write_text("\n".join(lines) + "\n")
    bad = vk.compare_exact(exact_roots(), vk.load_csv(bad_csv), vk.load_results_md(RES))
    assert len(bad) == 1 and "7x+1, SSI gauge" in bad[0] and "no row" in bad[0]


def test_missing_csv_file_confirms_nothing(tmp_path):
    bad = vk.compare_exact(exact_roots(), vk.load_csv(tmp_path / "absent.csv"),
                           vk.load_results_md(RES))
    assert len(bad) == 8


def test_perturbed_and_missing_results_md_values(tmp_path):
    bad_res = copy_with(tmp_path, RES, "| 0.343 |", "| 0.353 |", "results.md")
    bad = vk.compare_exact(exact_roots(), vk.load_csv(CSV), vk.load_results_md(bad_res))
    assert len(bad) == 1 and "results.md" in bad[0] and "0.353" in bad[0]

    # a stated root where the equation has none
    bad_res = copy_with(tmp_path, RES, "| 0.500 | −0.979 | — |", "| 0.500 | −0.979 | 5.000 |",
                        "results2.md")
    bad = vk.compare_exact(exact_roots(), vk.load_csv(CSV), vk.load_results_md(bad_res))
    assert len(bad) == 1 and "canonical Collatz, SSI gauge" in bad[0] and "computed none" in bad[0]

    # a row removed from the table
    text = "\n".join(ln for ln in RES.read_text(encoding="utf-8").splitlines()
                     if not ln.startswith("| 5x+1, SSI gauge"))
    gone = tmp_path / "results3.md"
    gone.write_text(text, encoding="utf-8")
    bad = vk.compare_exact(exact_roots(), vk.load_csv(CSV), vk.load_results_md(gone))
    assert len(bad) == 1 and "5x+1, SSI gauge" in bad[0] and "no row" in bad[0]


def test_summary_and_exit_status_change_with_a_perturbed_value(tmp_path, capsys):
    assert vk.main(["--quick", "--extra-seeds"]) == 0
    good = capsys.readouterr().out
    assert "16 of 16 comparisons confirmed" in good
    assert "NOT CONFIRMED" not in good

    bad_csv = copy_with(tmp_path, CSV, "2.7635", "2.7935", "scan_results.csv")
    assert vk.main(["--quick", "--extra-seeds", "--csv", str(bad_csv)]) == 1
    captured = capsys.readouterr()
    assert "15 of 16 comparisons" in captured.out
    assert "NOT CONFIRMED (1):" in captured.out
    assert "16 of 16 comparisons confirmed" not in captured.out
    assert "csv: NOT CONFIRMED" in captured.out
    assert "NOT CONFIRMED" in captured.err
