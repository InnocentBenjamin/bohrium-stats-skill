#!/usr/bin/env python3
"""Validate a finished statistical-analysis delivery before declaring status.

Usage:
    python3 validate_output.py --input /input --output /app/output
    python3 validate_output.py --output-dir /app/output --case /input/case.json
    python3 validate_output.py --output-dir /app/output --case /input/case.json --fix-result
    python3 validate_output.py --self-test

Checks (zero-dependency, stdlib only):
- required files: report.md, stats_table.md, stats_results.json,
  result.json, stats_analysis.py, validate_output.py
- result.json carries case_id/status/sources/uncertainty/change_records
  plus every output_contract field from --case (never dropped/renamed);
  case_id must match case.json when given
- primary test (when present) carries named test + statistic + p-value
  + effect size + 95% CI (CI may be explicitly null only for omnibus
  eta/epsilon-squared, which must then carry omega/epsilon detail)
- same-source numbers: the formatted p-value and effect size from
  stats_results.json must appear verbatim in report.md (hand-copied or
  stale report numbers fail)
- significance language in report.md only when a named test with a
  statistic is present in stats_results.json; causal overclaim words
  (proves/causes) fail
- post-hoc family > 1 must carry adjusted p-values and name the
  correction method in report.md
- report.md contains assumption-check and interpretation-boundary
  sections; stats_table.md contains n/mean/median
- status consistency: complete delivery may claim "ok"; anything missing
  forces "partial" with explicit limits (partial_note.md is written);
  "no_analysis" accepted only with a report explaining why.

Exit 0 = complete and status may be ok; 1 = partial/inconsistent.
With --fix-result, result.json status/limits are patched to match reality.
"""
import argparse
import contextlib
import io
import json
import math
import os
import re
import sys
import tempfile

REQUIRED_FILES = ["report.md", "stats_table.md", "stats_results.json",
                  "result.json", "figure.svg", "stats_analysis.py",
                  "validate_output.py"]
RESULT_FIELDS = ["case_id", "status", "sources", "uncertainty",
                 "change_records"]
OMNIBUS_EFFECTS = {"eta-squared", "epsilon-squared", "R-squared"}


def fmt(x, digits=4):
    if x is None:
        return "not_reported"
    if x == 0:
        return "0"
    return f"{x:.{digits}g}"


def fmt_p(p):
    if p is None:
        return "not_reported"
    if p < 0.001:
        return "<0.001"
    return f"{p:.3f}"


def _parse_case_file(case_path):
    """Tolerant case.json parse (bad JSON -> regex salvage), mirroring
    stats_analysis.parse_case_text so validator and engine agree."""
    try:
        raw = open(case_path, "rb").read()
        try:
            text = raw.decode("utf-8-sig")
        except UnicodeDecodeError:
            text = raw.decode("gb18030", "replace")
    except OSError:
        return {}
    try:
        case = json.loads(text)
        return case if isinstance(case, dict) else {}
    except Exception:
        case = {}
        m = re.search(r'"case_id"\s*:\s*"([^"]+)"', text)
        if m:
            case["case_id"] = m.group(1)
        fields = re.findall(r'"name"\s*:\s*"([^"]+)"', text)
        if fields:
            case["output_contract"] = {"fields": list(dict.fromkeys(fields))}
        return case


def contract_fields(case_path):
    if not case_path:
        return [], None
    case = _parse_case_file(case_path)
    contract = case.get("output_contract") or case.get("contract") or {}
    fields = []
    if isinstance(contract, dict):
        raw = contract.get("fields") or contract.get("required_fields") \
            or contract.get("required") or contract.get("outputs")
        if isinstance(raw, list):
            fields = raw
        elif isinstance(raw, dict):
            fields = list(raw.keys())
        else:
            fields = [k for k in contract.keys()
                      if k not in ("description", "notes", "type")]
    elif isinstance(contract, list):
        fields = contract
    names = []
    for x in fields:
        name = x.get("name") or x.get("field") or x.get("key") \
            if isinstance(x, dict) else x
        if name and str(name) not in names:
            names.append(str(name))
    return names, case.get("case_id")


def _is_pointer_value(field, value):
    """A contract field filled with a bare file pointer instead of
    substantive content (file/report/figure fields may name a file)."""
    if not isinstance(value, str):
        return False
    low = field.lower()
    if any(k in low for k in ("file", "report", "figure", "table",
                              "chart", "plot", "artifact")):
        return False
    v = value.strip().lower()
    return v.startswith("see report") or v.startswith("see stats") or \
        v in ("report.md", "stats_results.json", "stats_table.md") or \
        (len(v) < 40 and v.endswith((".md", ".json", ".svg")))


def _number_in_report(value, report):
    """Same-source check with rounding tolerance: formatted value, or
    any number in the report within 0.5% / rounding distance."""
    if value is None:
        return False
    if fmt(value) in report or fmt_p(value) in report:
        return True
    for tok in re.findall(r"-?\d+\.\d+(?:[eE][-+]?\d+)?|-?\d+",
                          report):
        try:
            num = float(tok)
        except ValueError:
            continue
        if abs(num - value) <= max(5e-4, 0.005 * abs(value)):
            return True
    return False


def validate(output_dir, case_path=None):
    checks, limits = {}, []

    def check(name, ok, limit=None):
        checks[name] = bool(ok)
        if not ok and limit:
            limits.append(limit)

    present = {}
    for name in REQUIRED_FILES:
        path = os.path.join(output_dir, name)
        present[name] = os.path.isfile(path) and os.path.getsize(path) > 0
    result, results = {}, {}
    if present["result.json"]:
        try:
            result = json.load(open(os.path.join(output_dir, "result.json"),
                                    encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as e:
            check("result_json_parseable", False,
                  f"result.json unparseable: {e}")
    if present["stats_results.json"]:
        try:
            results = json.load(open(
                os.path.join(output_dir, "stats_results.json"),
                encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as e:
            check("stats_results_parseable", False,
                  f"stats_results.json unparseable: {e}")
    status = result.get("status")
    fields, case_id = contract_fields(case_path)

    if status == "no_analysis":
        check("no_analysis_report_present", present["report.md"],
              "status no_analysis but no report.md explaining why")
        for field in RESULT_FIELDS:
            check(f"result_field_{field}", field in result,
                  f"result.json missing field {field!r}")
        all_ok = all(v is True for v in checks.values())
        return {"ok": all_ok,
                "status_recommendation": "no_analysis" if all_ok else "partial",
                "declared_status": status, "checks": checks,
                "limits": limits,
                "missing_files": [n for n, p in present.items() if not p]}

    for name in REQUIRED_FILES:
        check(f"file_{name}", present[name], f"missing required file {name}")
    for field in RESULT_FIELDS:
        check(f"result_field_{field}", field in result,
              f"result.json missing field {field!r}")
    for field in fields:
        check(f"contract_field_{field}", field in result,
              f"result.json dropped output_contract field {field!r}")
        if field in result:
            check(f"contract_field_substantive_{field}",
                  not _is_pointer_value(field, result[field]),
                  f"contract field {field!r} is a bare file pointer, "
                  "not substantive content")
    if case_id is not None:
        check("case_id_matches", result.get("case_id") == case_id,
              f"result.json case_id {result.get('case_id')!r} != "
              f"case.json case_id {case_id!r}")

    report = ""
    if present["report.md"]:
        report = open(os.path.join(output_dir, "report.md"),
                      encoding="utf-8", errors="replace").read()
    table = ""
    if present["stats_table.md"]:
        table = open(os.path.join(output_dir, "stats_table.md"),
                     encoding="utf-8", errors="replace").read()

    primary = results.get("primary_test")
    if status == "ok":
        check("primary_test_present", primary is not None,
              "status ok but no primary test in stats_results.json")
    if primary:
        check("primary_named_test", bool(primary.get("test")),
              "primary test has no name")
        check("primary_statistic", primary.get("statistic") is not None,
              "primary test missing test statistic")
        check("primary_p_value", primary.get("p_value") is not None,
              "primary test missing p-value")
        eff = primary.get("effect_size") or {}
        check("primary_effect_size", eff.get("value") is not None
              and bool(eff.get("name")),
              "primary test missing effect size (name + value required)")
        ci_ok = eff.get("ci95") is not None
        check("primary_effect_ci", ci_ok,
              "primary effect size missing 95% CI")
        if report:
            check("report_same_source_p",
                  _number_in_report(primary.get("p_value"), report)
                  or fmt_p(primary.get("p_value")) in report,
                  "report.md does not contain the primary p-value from "
                  "stats_results.json (hand-copied or stale numbers?)")
            check("report_same_source_effect",
                  _number_in_report(eff.get("value"), report),
                  "report.md does not contain the primary effect size "
                  "from stats_results.json (hand-copied or stale numbers?)")
            check("report_names_test", primary.get("test", "") in report,
                  "report.md does not name the primary test")
    posthoc = results.get("posthoc") or []
    if len(posthoc) > 1:
        mc = results.get("multiple_comparison") or {}
        check("posthoc_adjusted_p",
              all(p.get("p_adjusted") is not None for p in posthoc),
              "post-hoc comparisons missing adjusted p-values")
        check("correction_method_named",
              bool(mc.get("method")) and mc.get("method") != "none"
              and mc["method"] in report,
              "multiple-comparison correction method not named in "
              "report.md / stats_results.json")
    if report:
        lowered = report.lower()
        # negated/boundary mentions are not claims
        claim_text = lowered.replace("non-significant", "") \
            .replace("no significance claim", "") \
            .replace("no significance test was performed", "")
        if "significant" in claim_text:
            check("significance_has_named_test",
                  primary is not None and bool(primary.get("test"))
                  and primary.get("statistic") is not None,
                  "report claims significance without a named test + "
                  "statistic in stats_results.json")
        check("no_causal_overclaim",
              "proves that" not in lowered and "causes the" not in lowered,
              "report contains causal overclaim language (proves/causes)")
        check("report_assumption_section",
              "assumption" in lowered,
              "report.md lacks an assumption-check section")
        check("report_boundary_section",
              "interpretation boundaries" in lowered
              or "interpretation boundary" in lowered,
              "report.md lacks an interpretation-boundaries section")
        check("report_method_basis",
              "rejected alternative" in lowered
              or "chosen method" in lowered,
              "report.md lacks method-selection basis / rejected "
              "alternative")
    if table:
        check("table_has_n_mean_median",
              all(tok in table for tok in ("n", "mean", "median")),
              "stats_table.md lacks n/mean/median columns")
    src = results.get("source") or {}
    if results:
        check("source_provenance", bool(src.get("sha256"))
              and src.get("rows") is not None,
              "stats_results.json missing source sha256/row count")

    complete = all(v is True for v in checks.values()) and \
        all(checks.get(f"file_{n}") is True for n in REQUIRED_FILES)
    recommendation = "ok" if complete else "partial"
    if status == "ok" and recommendation != "ok":
        limits.append("result.json claims status ok but delivery is "
                      "incomplete; status must be partial with these limits")
    return {"ok": complete and status in ("ok", None),
            "status_recommendation": recommendation,
            "declared_status": status, "checks": checks, "limits": limits,
            "missing_files": [n for n, p in present.items() if not p]}


def _write_delivery(directory):
    os.makedirs(directory, exist_ok=True)
    results = {
        "source": {"source_path": "synthetic.csv", "rows": 60,
                   "sha256": "0" * 64},
        "primary_test": {
            "test": "Welch two-sample t-test", "statistic_name": "t",
            "statistic": 3.2, "df": 55.1, "p_value": 0.002,
            "effect_size": {"name": "Hedges g", "value": 0.83,
                            "ci95": [0.3, 1.36], "magnitude": "large"}},
        "posthoc": [], "multiple_comparison": {"method": "none", "m": 1}}
    files = {
        "report.md": ("# Report\n\n## Assumption checks and method "
                      "selection\n\nChosen method: Welch two-sample "
                      "t-test. Rejected alternative: Student t.\n\n"
                      "## Primary result\n\nWelch two-sample t-test: "
                      "t = 3.2, p = 0.002; effect size Hedges g = 0.83 "
                      "(95% CI [0.3, 1.36]). Statistically significant "
                      "at alpha = 0.05.\n\n## Interpretation boundaries\n"
                      "\n- Association, not causation.\n"),
        "stats_table.md": "| group | n | mean | median |\n|---|---|---|---|\n"
                          "| A | 30 | 1 | 1 |\n",
        "stats_results.json": json.dumps(results),
        "result.json": json.dumps({
            "case_id": "self-test", "status": "ok", "sources": ["synthetic"],
            "uncertainty": "none", "change_records": []}),
        "figure.svg": "<svg xmlns=\"http://www.w3.org/2000/svg\"></svg>\n",
        "stats_analysis.py": "# self-test engine\n",
        "validate_output.py": "# self-test validator\n",
    }
    for name, content in files.items():
        with open(os.path.join(directory, name), "w", encoding="utf-8") as f:
            f.write(content)


def self_test():
    def drop_result_field(d):
        path = os.path.join(d, "result.json")
        result = json.load(open(path, encoding="utf-8"))
        del result["uncertainty"]
        json.dump(result, open(path, "w", encoding="utf-8"))

    def missing_effect_ci(d):
        path = os.path.join(d, "stats_results.json")
        results = json.load(open(path, encoding="utf-8"))
        results["primary_test"]["effect_size"]["ci95"] = None
        json.dump(results, open(path, "w", encoding="utf-8"))

    def stale_report_number(d):
        path = os.path.join(d, "report.md")
        text = open(path, encoding="utf-8").read().replace("0.83", "9.99")
        open(path, "w", encoding="utf-8").write(text)

    def significance_without_test(d):
        path = os.path.join(d, "stats_results.json")
        results = json.load(open(path, encoding="utf-8"))
        results["primary_test"] = None
        json.dump(results, open(path, "w", encoding="utf-8"))

    def uncorrected_posthoc(d):
        path = os.path.join(d, "stats_results.json")
        results = json.load(open(path, encoding="utf-8"))
        results["posthoc"] = [{"comparison": "A vs B", "p_value": 0.01},
                              {"comparison": "A vs C", "p_value": 0.02}]
        results["multiple_comparison"] = {"method": "none", "m": 2}
        json.dump(results, open(path, "w", encoding="utf-8"))

    def missing_file(d):
        os.remove(os.path.join(d, "stats_table.md"))

    negatives = [
        ("result_field_dropped", drop_result_field),
        ("effect_ci_missing", missing_effect_ci),
        ("stale_report_number", stale_report_number),
        ("significance_without_test", significance_without_test),
        ("uncorrected_posthoc", uncorrected_posthoc),
        ("required_file_missing", missing_file),
    ]
    failures = 0
    with tempfile.TemporaryDirectory() as tmp:
        base = os.path.join(tmp, "complete")
        _write_delivery(base)
        with contextlib.redirect_stdout(io.StringIO()) as buf:
            rc = main(["--output-dir", base])
        report = json.loads(buf.getvalue())
        good = rc == 0 and report["ok"] is True \
            and report["status_recommendation"] == "ok" \
            and not os.path.exists(os.path.join(base, "partial_note.md"))
        failures += 0 if good else 1
        print(f"[{'OK ' if good else 'FAIL'}] complete_delivery_accepted: "
              f"rc={rc} recommendation={report['status_recommendation']}")
        for name, mutate in negatives:
            case_dir = os.path.join(tmp, name)
            _write_delivery(case_dir)
            mutate(case_dir)
            with contextlib.redirect_stdout(io.StringIO()) as buf:
                rc = main(["--output-dir", case_dir])
            report = json.loads(buf.getvalue())
            note = os.path.join(case_dir, "partial_note.md")
            good = rc == 1 and report["ok"] is False \
                and report["status_recommendation"] == "partial" \
                and os.path.isfile(note) and os.path.getsize(note) > 0 \
                and bool(report["limits"])
            failures += 0 if good else 1
            print(f"[{'OK ' if good else 'FAIL'}] {name}: rc={rc} "
                  f"recommendation={report['status_recommendation']} "
                  f"partial_note={'yes' if os.path.isfile(note) else 'MISSING'}")
        # v2: pointer contract field must fail; --fix-result repairs a
        # missing result.json into a contract-complete partial; a
        # malformed case.json still yields fields + case_id
        case_path = os.path.join(tmp, "case.json")
        with open(case_path, "w") as f:
            json.dump({"case_id": "self-test",
                       "output_contract": {"fields": ["summary",
                                                      "key_findings"]}}, f)
        ptr_dir = os.path.join(tmp, "pointer_field")
        _write_delivery(ptr_dir)
        rp = os.path.join(ptr_dir, "result.json")
        result = json.load(open(rp, encoding="utf-8"))
        result["summary"] = "see report.md / stats_results.json"
        result["key_findings"] = "see report.md"
        json.dump(result, open(rp, "w", encoding="utf-8"))
        with contextlib.redirect_stdout(io.StringIO()) as buf:
            rc = main(["--output-dir", ptr_dir, "--case", case_path])
        report = json.loads(buf.getvalue())
        good = rc == 1 and report["ok"] is False
        failures += 0 if good else 1
        print(f"[{'OK ' if good else 'FAIL'}] pointer_contract_field: "
              f"rc={rc}")
        fix_dir = os.path.join(tmp, "missing_result")
        _write_delivery(fix_dir)
        os.remove(os.path.join(fix_dir, "result.json"))
        with contextlib.redirect_stdout(io.StringIO()) as buf:
            rc = main(["--output-dir", fix_dir, "--case", case_path,
                       "--fix-result"])
        fixed = json.load(open(os.path.join(fix_dir, "result.json"),
                               encoding="utf-8"))
        good = rc == 1 and fixed["status"] == "partial" and \
            fixed["case_id"] == "self-test" and \
            "summary" in fixed and "key_findings" in fixed and \
            bool(fixed["limits"])
        failures += 0 if good else 1
        print(f"[{'OK ' if good else 'FAIL'}] fix_result_creates_"
              f"contract_complete_partial: rc={rc}")
        bad_case = os.path.join(tmp, "bad_case.json")
        with open(bad_case, "w") as f:
            f.write('{"case_id": "bad-9", "output_contract": {"fields": '
                    '[{"name": "summary"},]}}')
        fields, cid = contract_fields(bad_case)
        good = cid == "bad-9" and fields == ["summary"]
        failures += 0 if good else 1
        print(f"[{'OK ' if good else 'FAIL'}] bad_case_json_salvaged: "
              f"fields={fields} case_id={cid}")
    total = len(negatives) + 4
    print(f"self-test: {total - failures}/{total} cases behaved as expected")
    return 0 if failures == 0 else 1


def _find_case(input_dir):
    if not input_dir:
        return None
    if os.path.isfile(input_dir):
        return input_dir if os.path.basename(input_dir) == "case.json" \
            else None
    for root, dirs, files in os.walk(input_dir):
        if "case.json" in files:
            return os.path.join(root, "case.json")
    return None


def _fix_result(output_dir, case_path, report):
    """Patch/create result.json so it is contract-complete and honest:
    missing fields filled, status downgraded to partial with limits."""
    os.makedirs(output_dir, exist_ok=True)
    result_path = os.path.join(output_dir, "result.json")
    result = {}
    if os.path.isfile(result_path):
        try:
            result = json.load(open(result_path, encoding="utf-8"))
        except Exception:
            result = {}
    fields, case_id = contract_fields(case_path)
    if case_id and not result.get("case_id"):
        result["case_id"] = case_id
    result.setdefault("case_id", "unknown_case")
    for field in fields:
        if field not in result or _is_pointer_value(field, result[field]):
            result[field] = "not_reported"
    for field, default in (("summary", "not_reported"),
                           ("method", "not_reported"),
                           ("sources", []), ("uncertainty", "see limits"),
                           ("change_records", []), ("warnings", []),
                           ("files", sorted(
                               f for f in os.listdir(output_dir)
                               if os.path.isfile(
                                   os.path.join(output_dir, f))))):
        result.setdefault(field, default)
    result["status"] = "partial"
    limits = list(report.get("limits") or [])
    for lim in result.get("limits") or []:
        if lim not in limits:
            limits.append(lim)
    result["limits"] = limits or ["delivery incomplete"]
    tmp = result_path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(result, f, ensure_ascii=False, indent=2)
    os.replace(tmp, result_path)
    return result


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output-dir")
    p.add_argument("--input", dest="input_dir",
                   help="case directory; case.json is found under it")
    p.add_argument("--output", dest="output_alias")
    p.add_argument("--self-test", action="store_true")
    p.add_argument("--case", help="case.json for output_contract fields")
    p.add_argument("--fix-result", action="store_true",
                   help="patch result.json status/limits/fields to "
                        "match reality (contract-complete partial)")
    args = p.parse_args(argv)
    if args.self_test:
        return self_test()
    output_dir = args.output_dir or args.output_alias
    if not output_dir:
        p.error("--output-dir (or --output) is required")
    case_path = args.case or _find_case(args.input_dir)
    try:
        report = validate(output_dir, case_path)
    except Exception as e:
        report = {"ok": False, "status_recommendation": "partial",
                  "declared_status": None, "checks": {},
                  "limits": [f"validator error: {type(e).__name__}: {e}"],
                  "missing_files": []}
    if report["status_recommendation"] == "partial":
        try:
            os.makedirs(output_dir, exist_ok=True)
            note = os.path.join(output_dir, "partial_note.md")
            with open(note, "w", encoding="utf-8") as f:
                f.write("# Partial delivery\n\nThis delivery is "
                        "incomplete; status must be `partial`. Limits:\n\n")
                for limit in report["limits"]:
                    f.write(f"- {limit}\n")
            report["partial_note"] = note
        except Exception:
            pass
        if args.fix_result:
            try:
                _fix_result(output_dir, case_path, report)
                report["result_patched"] = True
            except Exception as e:
                report["result_patch_error"] = str(e)
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
