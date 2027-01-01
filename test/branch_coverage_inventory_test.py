#!/usr/bin/env python3
"""Drift and execution-evidence checks for test/branch_coverage_inventory.json.

The inventory is the branch-coverage truth table for main.oxoflow:
  * every rule template (172) with its when predicate, atoms, fan-out kind,
    scatter/output_pattern flags and default live-run classification;
  * the full [config] default snapshot and when-atom list;
  * pair-wildcard gating metadata for the 43 pair-fanned rules;
  * actual execution evidence appended by each test harness to
    SAREK_EXECUTED_MANIFEST (never inferred from rule names).

This test recomputes all derived fields directly from main.oxoflow and fails
on drift (rule set, when predicates, atoms, config defaults, classifications,
pair metadata, counts, hardening pattern counts, metadata scope). It also runs
mutation self-tests proving those drift assertions fail on edits, and — when
SAREK_EXECUTED_MANIFEST is set by test/run.sh — cross-checks the committed
evidence against the actual manifest from this test run (exact per-rule run
counts, total runs and module sets).
"""
import collections
import copy
import importlib.util
import json
import os
import re
import shutil
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INV_PATH = os.path.join(ROOT, "test", "branch_coverage_inventory.json")
TRUTH_PATH = os.path.join(ROOT, "test", "test_branch_truth_table.py")


def load_truth_module():
    spec = importlib.util.spec_from_file_location("sarek_truth", TRUTH_PATH)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


tt = load_truth_module()


def fail(msg):
    print("FAIL(branch coverage inventory): " + msg)
    sys.exit(1)


def check(cond, msg):
    if not cond:
        fail(msg)


def read(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def parse_manifest_lines(lines):
    """Parse `rule<TAB>module` manifest lines into per-rule Counters."""
    actual = collections.defaultdict(collections.Counter)
    errors = []
    total = 0
    for lineno, line in enumerate(lines, 1):
        line = line.rstrip("\n")
        if not line:
            continue
        parts = line.split("\t")
        if len(parts) != 2 or not parts[0] or not parts[1]:
            errors.append("malformed manifest line %d: %r" % (lineno, line))
            continue
        rule, module = parts
        actual[rule][module] += 1
        total += 1
    return actual, total, errors


def manifest_evidence_errors(actual, inv):
    """Return errors comparing an actual manifest to committed evidence.

    Enforces exact rule membership, per-rule run counts and module sets,
    total runs (execution_evidence.total_runs and
    summary.test_manifest_runs), and distinct module totals
    (summary.test_manifest_modules).
    """
    errors = []
    ev = inv.get("execution_evidence") or {}
    ev_rules = ev.get("rules") or {}
    committed_rules = set(ev_rules)
    actual_rules = {rule for rule, counter in actual.items()
                    if any(isinstance(c, int) and not isinstance(c, bool)
                           and c > 0 for c in counter.values())}
    missing = sorted(committed_rules - actual_rules)
    extra = sorted(actual_rules - committed_rules)
    if missing or extra:
        errors.append(
            "manifest rule set differs from inventory: missing=%s extra=%s"
            % (missing[:10], extra[:10]))
    total = 0
    actual_modules = set()
    for rule in sorted(actual_rules):
        for module, count in actual[rule].items():
            if (not isinstance(count, int) or isinstance(count, bool)
                    or count < 0):
                errors.append("manifest invalid count %s/%s=%r"
                              % (rule, module, count))
                continue
            total += count
            if count:
                actual_modules.add(module)
    committed_union = set()
    for rule in sorted(actual_rules & committed_rules):
        entry = ev_rules[rule] or {}
        committed_mods_raw = entry.get("modules")
        if (not isinstance(committed_mods_raw, list)
                or not committed_mods_raw
                or not all(isinstance(m, str) and m
                           for m in committed_mods_raw)):
            errors.append("rule %s evidence modules invalid" % rule)
            continue
        if len(committed_mods_raw) != len(set(committed_mods_raw)):
            errors.append("rule %s evidence modules contain duplicates"
                          % rule)
        committed_mods = set(committed_mods_raw)
        actual_mods = {m for m, c in actual[rule].items()
                       if isinstance(c, int) and not isinstance(c, bool)
                       and c > 0}
        if actual_mods != committed_mods:
            errors.append(
                "rule %s manifest modules differ from inventory: "
                "missing=%s extra=%s"
                % (rule, sorted(committed_mods - actual_mods),
                   sorted(actual_mods - committed_mods)))
        committed_runs = entry.get("runs")
        actual_runs = sum(c for c in actual[rule].values()
                          if isinstance(c, int) and not isinstance(c, bool)
                          and c > 0)
        if (not isinstance(committed_runs, int)
                or isinstance(committed_runs, bool)
                or committed_runs < 1):
            errors.append("rule %s evidence runs invalid: %r"
                          % (rule, committed_runs))
        elif committed_runs != actual_runs:
            errors.append(
                "rule %s manifest runs differ from inventory: "
                "actual=%d inventory=%d"
                % (rule, actual_runs, committed_runs))
    for entry in ev_rules.values():
        mods = (entry or {}).get("modules")
        if isinstance(mods, list):
            committed_union.update(m for m in mods
                                   if isinstance(m, str) and m)
    if actual_modules != committed_union:
        errors.append(
            "manifest module set differs from inventory union: "
            "missing=%s extra=%s"
            % (sorted(committed_union - actual_modules),
               sorted(actual_modules - committed_union)))
    ev_total = ev.get("total_runs")
    ev_total_valid = (isinstance(ev_total, int)
                      and not isinstance(ev_total, bool))
    if not ev_total_valid:
        errors.append("execution_evidence.total_runs missing/invalid: %r"
                      % (ev_total,))
    elif ev_total != total:
        errors.append(
            "manifest total runs %d differs from execution_evidence"
            ".total_runs %d" % (total, ev_total))
    summary = inv.get("summary") or {}
    s_runs = summary.get("test_manifest_runs")
    s_runs_valid = isinstance(s_runs, int) and not isinstance(s_runs, bool)
    if not s_runs_valid:
        errors.append("summary.test_manifest_runs missing/invalid: %r"
                      % (s_runs,))
    elif s_runs != total:
        errors.append(
            "manifest total runs %d differs from summary.test_manifest_runs "
            "%d" % (total, s_runs))
    s_modules = summary.get("test_manifest_modules")
    s_modules_valid = (isinstance(s_modules, int)
                       and not isinstance(s_modules, bool))
    if not s_modules_valid:
        errors.append("summary.test_manifest_modules missing/invalid: %r"
                      % (s_modules,))
    elif s_modules != len(actual_modules):
        errors.append(
            "manifest distinct module count %d differs from summary"
            ".test_manifest_modules %d"
            % (len(actual_modules), s_modules))
    if ev_total_valid and s_runs_valid and s_runs != ev_total:
        errors.append(
            "summary.test_manifest_runs %d differs from execution_evidence"
            ".total_runs %d" % (s_runs, ev_total))
    if s_modules_valid and s_modules != len(committed_union):
        errors.append(
            "summary.test_manifest_modules %d differs from inventory "
            "module union %d" % (s_modules, len(committed_union)))
    return errors


def atom_list(when):
    return sorted(set(re.findall(r"(?:config|wildcard)\.[A-Za-z0-9_]+",
                                 when or "")))


def derive_static_fields(text):
    """Recompute inventory-derived fields from the workflow text."""
    config = tt.parse_config(text)
    rules = tt.parse_rules(text)
    names = [r["name"] for r in rules]
    instances, template_of = tt.model_plan(rules, config, [])
    deferred = [n for n in names if n not in set(template_of.values())]
    pair_rules = [r["name"] for r in rules
                  if tt.mentions(r["trigger"], tt.PAIR_WILDCARDS)]
    # Gather per-template instance statuses.
    by_template = collections.defaultdict(list)
    for inst_name, status in instances.items():
        by_template[template_of[inst_name]].append((inst_name, status))
    when_atoms = sorted(set(
        a for r in rules for a in re.findall(
            r"(?:config|wildcard)\.[A-Za-z0-9_]+", r["when"] or "")))
    config_atoms = sorted(a.split(".", 1)[1] for a in when_atoms
                          if a.startswith("config."))
    wildcard_atoms = sorted(a for a in when_atoms
                            if a.startswith("wildcard."))
    rule_entries = []
    for rule in rules:
        name = rule["name"]
        is_pair = name in pair_rules
        is_deferred = name in deferred
        is_group = tt.mentions(rule["trigger"], tt.GROUP_WILDCARDS)
        insts = by_template.get(name, [])
        run_count = sum(1 for _n, s in insts if s == "run")
        skip_count = sum(1 for _n, s in insts if s == "skip")
        if is_deferred:
            classification = "deferred"
            reason = ("output_pattern consumer of fresh wildcard {part} "
                      "from fastp_split; absent from the static dry-run plan "
                      "until runtime part discovery")
        elif run_count > 0:
            classification = "executed"
            reason = "run in default dry-run plan (live-default)"
        else:
            classification = "plan-skipped"
            if is_pair:
                reason = ("when condition false (wildcard.control unbound: "
                          "header-only config/somatic_pairs.tsv leaves the "
                          "pair rule unexpanded)")
            else:
                reason = "when condition false at plan time"
        rule_entries.append({
            "name": name,
            "when": rule["when"],
            "atoms": atom_list(rule["when"]),
            "pair_wildcard": is_pair,
            "group_sample_fanout": is_group,
            "scatter_variable": (rule["scatter"]["variable"]
                                 if rule["scatter"] else None),
            "output_pattern_producer": bool(rule["output_pattern"]),
            "deferred_output_pattern": is_deferred,
            "live_default": {
                "classification": classification,
                "reason": reason,
                "instances": len(insts),
                "run": run_count,
                "skip": skip_count,
            },
        })
    live_counts = collections.Counter(
        e["live_default"]["classification"] for e in rule_entries)
    summary = {
        "rule_templates": len(rules),
        "rules_executed_live_default": live_counts["executed"],
        "rules_runtime_skipped_default": 0,
        "rules_plan_skipped_default": live_counts["plan-skipped"],
        "rules_deferred_output_pattern": live_counts["deferred"],
        "default_dag_instances": len(instances),
        "default_run_instances": sum(1 for v in instances.values()
                                     if v == "run"),
        "default_skipped_instances": sum(1 for v in instances.values()
                                         if v == "skip"),
        "pair_wildcard_rules": len(pair_rules),
        "pair_wildcard_rule_names": pair_rules,
    }
    # Hardening pattern counts over the 172 rule shells (informational
    # summary that also drifts with workflow edits).
    hardening_counts = {
        "set_euo_pipefail": sum(1 for r in rules
                                if "set -euo pipefail" in r["shell"]),
        "clear_declared": sum(1 for r in rules
                              if "clear_declared" in r["shell"]),
        "private_mktemp_scratch": sum(
            1 for r in rules if "SCRATCH=$(mktemp -d" in r["shell"]),
        "cleanup_trap": sum(1 for r in rules
                            if "trap cleanup EXIT" in r["shell"]),
        "fail_closed_output_check": sum(
            1 for r in rules if "did not produce required output" in r["shell"]),
    }
    return {
        "config_defaults": config,
        "rules": rule_entries,
        "summary": summary,
        "when_atoms": {
            "config": config_atoms,
            "wildcard": wildcard_atoms,
            "total": len(when_atoms),
        },
        "hardening_counts": hardening_counts,
        "pair_rules": pair_rules,
        "deferred": deferred,
        "names": names,
    }


def check_inventory(inv, text):
    """Return a list of drift/evidence errors (empty when valid)."""
    errors = []
    try:
        derived = derive_static_fields(text)
    except Exception as exc:
        return ["workflow parse/model error: %s" % exc]
    if inv.get("schema") != "oxo-flow-sarek-branch-coverage-inventory/v1":
        errors.append("schema string mismatch")
    if inv.get("workflow") != "main.oxoflow":
        errors.append("workflow field mismatch")
    if inv.get("config_defaults") != derived["config_defaults"]:
        errors.append("config_defaults drift")
        a, b = inv.get("config_defaults") or {}, derived["config_defaults"]
        for k in sorted(set(a) | set(b)):
            if a.get(k) != b.get(k):
                errors.append("  config %s: inventory=%r workflow=%r"
                              % (k, a.get(k), b.get(k)))
    inv_rules = inv.get("rules") or []
    inv_names = [r.get("name") for r in inv_rules]
    if inv_names != derived["names"]:
        errors.append("rule list/order drift (inventory %d vs workflow %d)"
                      % (len(inv_names), len(derived["names"])))
    by_name = {}
    for r in inv_rules:
        by_name[r.get("name")] = r
    for exp in derived["rules"]:
        got = by_name.get(exp["name"])
        if got is None:
            errors.append("rule missing from inventory: " + exp["name"])
            continue
        for key in ("when", "atoms", "pair_wildcard",
                    "group_sample_fanout", "scatter_variable",
                    "output_pattern_producer", "deferred_output_pattern",
                    "live_default"):
            if got.get(key) != exp[key]:
                errors.append("rule drift %s.%s: inventory=%r expected=%r"
                              % (exp["name"], key, got.get(key), exp[key]))
    inv_sum = inv.get("summary") or {}
    for key, value in derived["summary"].items():
        if inv_sum.get(key) != value:
            errors.append("summary drift %s: inventory=%r expected=%r"
                          % (key, inv_sum.get(key), value))
    # Execution evidence shape + consistency with per-rule evidence.
    ev = inv.get("execution_evidence") or {}
    ev_rules = ev.get("rules") or {}
    if not isinstance(ev_rules, dict) or not ev_rules:
        errors.append("execution_evidence.rules missing/empty")
    for r in inv_rules:
        name = r.get("name")
        ebt = r.get("executed_by_tests")
        ev_entry = ev_rules.get(name)
        if ev_entry is None:
            if ebt:
                errors.append("rule %s has executed_by_tests but no "
                              "execution_evidence entry" % name)
            continue
        if not ebt:
            errors.append("rule %s has execution_evidence but empty "
                          "executed_by_tests" % name)
            continue
        mods = ebt.get("modules")
        if mods != ev_entry.get("modules"):
            errors.append("rule %s evidence modules inconsistent" % name)
        if not mods or not all(isinstance(m, str) and m for m in mods):
            errors.append("rule %s evidence modules invalid" % name)
        if ebt.get("runs") != ev_entry.get("runs") or \
                not isinstance(ebt.get("runs"), int) or ebt.get("runs") < 1:
            errors.append("rule %s evidence runs invalid" % name)
    if set(ev_rules) != set(r.get("name") for r in inv_rules
                            if r.get("executed_by_tests")):
        errors.append("execution_evidence rule set differs from "
                      "per-rule executed_by_tests")
    # Internal evidence totals/module counts must agree with the per-rule
    # evidence and summary (checked even when no manifest is supplied).
    if isinstance(ev_rules, dict) and ev_rules:
        runs_vals = []
        mod_union = set()
        for name, entry in ev_rules.items():
            if not isinstance(entry, dict):
                errors.append("execution_evidence entry invalid: %s" % name)
                continue
            runs = entry.get("runs")
            if (isinstance(runs, int) and not isinstance(runs, bool)
                    and runs >= 1):
                runs_vals.append(runs)
            else:
                errors.append("execution_evidence runs invalid for %s"
                              % name)
            mods = entry.get("modules")
            if isinstance(mods, list):
                mod_union.update(m for m in mods
                                 if isinstance(m, str) and m)
        ev_total = ev.get("total_runs")
        ev_total_valid = (isinstance(ev_total, int)
                          and not isinstance(ev_total, bool))
        if not ev_total_valid:
            errors.append("execution_evidence.total_runs missing/invalid")
        elif ev_total != sum(runs_vals):
            errors.append("execution_evidence.total_runs %r != sum of rule "
                          "runs %d" % (ev_total, sum(runs_vals)))
        inv_summary = inv.get("summary") or {}
        s_runs = inv_summary.get("test_manifest_runs")
        if s_runs != ev_total:
            errors.append("summary.test_manifest_runs %r != "
                          "execution_evidence.total_runs %r"
                          % (s_runs, ev_total))
        s_modules = inv_summary.get("test_manifest_modules")
        if s_modules != len(mod_union):
            errors.append("summary.test_manifest_modules %r != inventory "
                          "module union %d" % (s_modules, len(mod_union)))
    inv_atoms = inv.get("when_atoms") or {}
    for key, value in derived["when_atoms"].items():
        if inv_atoms.get(key) != value:
            errors.append("when_atoms drift %s: inventory=%r expected=%r"
                          % (key, inv_atoms.get(key), value))
    inv_h = (inv.get("hardening") or {}).get("pattern_counts") or {}
    for key, value in derived["hardening_counts"].items():
        if inv_h.get(key) != value:
            errors.append("hardening pattern count drift %s: inventory=%r "
                          "expected=%r" % (key, inv_h.get(key), value))
    gating = inv.get("pair_wildcard_gating") or {}
    if gating.get("rules_total") != len(derived["pair_rules"]):
        errors.append("pair_wildcard_gating.rules_total drift")
    if gating.get("rule_names") != derived["pair_rules"]:
        errors.append("pair_wildcard_gating.rule_names drift")
    if len(derived["pair_rules"]) != 43:
        errors.append("pair-wildcard rule count is not 43 (got %d)"
                      % len(derived["pair_rules"]))
    for section in ("hardening", "fixed_review_lows_pr43",
                    "deviations_and_gaps", "execution_evidence",
                    "pair_wildcard_gating"):
        if section not in inv:
            errors.append("missing top-level inventory section: " + section)
    return errors


def check_metadata(inv, text):
    meta = json.loads(read(os.path.join(ROOT, "metadata.json")))
    derived = derive_static_fields(text)
    errors = []
    if meta.get("rule_count") != len(derived["names"]):
        errors.append("metadata.rule_count %r != %d"
                      % (meta.get("rule_count"), len(derived["names"])))
    if sorted(meta.get("scope", [])) != sorted(derived["names"]):
        errors.append("metadata.scope differs from workflow rule set")
    if inv.get("upstream", {}).get("commit") != meta.get("source", {}).get("sha"):
        errors.append("inventory upstream commit differs from metadata source sha")
    return errors


def check_manifest(inv, manifest_path=None):
    manifest = (manifest_path if manifest_path is not None
                else os.environ.get("SAREK_EXECUTED_MANIFEST"))
    if not manifest:
        return None
    if not os.path.exists(manifest):
        fail("SAREK_EXECUTED_MANIFEST set but file missing: " + manifest)
    with open(manifest, encoding="utf-8") as fh:
        actual, total, errors = parse_manifest_lines(fh)
    if errors:
        fail(errors[0])
    errors = manifest_evidence_errors(actual, inv)
    if errors:
        fail("manifest cross-check failed:\n  " + "\n  ".join(errors[:40]))
    active_rules = {rule for rule, counter in actual.items()
                    if any(c > 0 for c in counter.values())}
    actual_modules = {m for counter in actual.values()
                      for m, c in counter.items() if c > 0}
    return {"tests": len(active_rules),
            "runs": total,
            "modules": len(actual_modules)}


def mutation_self_tests(inv, text):
    """Prove the drift checker rejects inventory/workflow/literal edits."""
    check(not check_inventory(inv, text),
          "baseline inventory does not validate: %s"
          % check_inventory(inv, text)[:3])
    mutations = []

    def expect_error(label, inv2, text2):
        errs = check_inventory(inv2, text2)
        check(bool(errs), "mutation NOT detected: " + label)
        mutations.append(label)

    # Inventory-side mutations
    inv2 = copy.deepcopy(inv)
    inv2["config_defaults"]["trim_fastq"] = not inv2["config_defaults"]["trim_fastq"]
    expect_error("inventory config default change", inv2, text)

    inv2 = copy.deepcopy(inv)
    for r in inv2["rules"]:
        if r["name"] == "gatk_haplotypecaller":
            r["when"] = "config.call_haplotypecaller"
            break
    expect_error("inventory rule when change", inv2, text)

    inv2 = copy.deepcopy(inv)
    for r in inv2["rules"]:
        if r["name"] == "gatk_haplotypecaller":
            r["atoms"].append("config.wes")
            break
    expect_error("inventory atom list change", inv2, text)

    inv2 = copy.deepcopy(inv)
    inv2["rules"] = [r for r in inv2["rules"]
                     if r["name"] != "gatk_bwa_mem"
                     and r["name"] != "bwa_mem"]
    expect_error("inventory missing rule entry", inv2, text)

    inv2 = copy.deepcopy(inv)
    for r in inv2["rules"]:
        if r["name"] == "cnvkit_batch":
            r["pair_wildcard"] = False
            break
    expect_error("inventory pair flag change", inv2, text)

    inv2 = copy.deepcopy(inv)
    inv2["pair_wildcard_gating"]["rule_names"] = \
        inv2["pair_wildcard_gating"]["rule_names"][:-1]
    expect_error("inventory pair rule list change", inv2, text)

    inv2 = copy.deepcopy(inv)
    for r in inv2["rules"]:
        if r.get("executed_by_tests"):
            r["executed_by_tests"]["modules"] = ["bogus.py"]
            break
    expect_error("inventory evidence module change", inv2, text)

    # Workflow-side mutations
    text2 = text.replace("wes = false", "wes = true", 1)
    expect_error("workflow config default change", inv, text2)

    text2 = text.replace(
        'when = "config.call_haplotypecaller && !config.joint_germline && '
        '!config.scatter_gatk"',
        'when = "config.call_haplotypecaller && !config.joint_germline"', 1)
    check(text2 != text, "workflow when mutation target missing")
    expect_error("workflow when change", inv, text2)

    text2 = text.replace(
        'name = "bwa_mem"', 'name = "bwa_mem_renamed"', 1)
    check(text2 != text, "workflow rule-name mutation target missing")
    expect_error("workflow rule rename", inv, text2)

    text2 = text.replace(
        'when = "config.call_mutect2 && wildcard.control != \'\'"',
        'when = "config.call_mutect2 && config.wes && wildcard.control != \'\'"',
        1)
    check(text2 != text, "workflow atom mutation target missing")
    expect_error("workflow when atom change", inv, text2)

    text2 = text.replace(
        'scatter = { variable = "chr", values_from = "config.chromosomes" }',
        'scatter = { variable = "chrom", values_from = "config.chromosomes" }',
        1)
    check(text2 != text, "workflow scatter mutation target missing")
    expect_error("workflow scatter variable change", inv, text2)

    text2 = text.replace(
        'name = "fastp_split"\n', 'name = "fastp_split"\n', 1)
    text2 = text.replace(
        "{config.out_dir}/preprocessing/fastp/{sample}/{part}.",
        "{config.out_dir}/preprocessing/fastp/{sample}/{chunk}.", 1)
    check(text2 != text, "workflow output_pattern mutation target missing")
    expect_error("workflow output_pattern wildcard change", inv, text2)

    # Manifest evidence cross-check mutations: prove exact per-rule run
    # counts, totals and module sets are enforced, not just rule/module
    # membership. Build a synthetic manifest matching the committed evidence
    # (each recorded module once, remaining runs on the first module).
    lines = []
    ev_rules = (inv.get("execution_evidence") or {}).get("rules", {})
    for rule in sorted(ev_rules):
        entry = ev_rules[rule]
        mods = entry.get("modules") or []
        runs = entry.get("runs") or 0
        for module in mods:
            lines.append("%s\t%s" % (rule, module))
        for _ in range(max(0, runs - len(mods))):
            lines.append("%s\t%s" % (rule, mods[0]))
    actual, actual_total, parse_errs = parse_manifest_lines(lines)
    check(not parse_errs, "synthetic manifest parse error: %s"
          % parse_errs[:1])
    check(actual_total == (inv.get("execution_evidence") or {})
          .get("total_runs"),
          "synthetic manifest total drift: %d" % actual_total)
    base_errs = manifest_evidence_errors(actual, inv)
    check(not base_errs,
          "synthetic manifest baseline does not validate: %s"
          % base_errs[:3])

    def expect_manifest_error(label, actual2, inv2):
        errs = manifest_evidence_errors(actual2, inv2)
        check(bool(errs), "manifest mutation NOT detected: " + label)
        mutations.append(label)

    def clone_actual():
        return collections.defaultdict(
            collections.Counter,
            {rule: collections.Counter(counter)
             for rule, counter in actual.items()})

    run_rule = sorted(actual)[0]
    for rule in sorted(actual):
        if sum(actual[rule].values()) > len(actual[rule]):
            run_rule = rule
            break
    multi_rule = None
    for rule in sorted(actual):
        if len([m for m in actual[rule] if actual[rule][m]]) > 1:
            multi_rule = rule
            break
    check(multi_rule is not None,
          "no multi-module rule available for manifest module mutation")

    # Manifest per-rule run count altered (one executed line dropped).
    actual2 = clone_actual()
    mod = sorted(m for m in actual2[run_rule] if actual2[run_rule][m])[0]
    actual2[run_rule][mod] -= 1
    expect_manifest_error("manifest per-rule run count change",
                          actual2, inv)

    # Manifest module set altered (one line attributed to another module;
    # the per-rule run total is unchanged).
    actual2 = clone_actual()
    mod_from = sorted(m for m in actual2[multi_rule]
                      if actual2[multi_rule][m])[0]
    actual2[multi_rule][mod_from] -= 1
    actual2[multi_rule]["bogus_module.py"] += 1
    expect_manifest_error("manifest per-rule module set change",
                          actual2, inv)

    # Inventory-side evidence mutations caught by the manifest cross-check.
    inv2 = copy.deepcopy(inv)
    inv2["execution_evidence"]["rules"][run_rule]["runs"] += 1
    expect_manifest_error("inventory per-rule evidence runs change",
                          actual, inv2)

    inv2 = copy.deepcopy(inv)
    inv2["execution_evidence"]["total_runs"] += 1
    expect_manifest_error("inventory execution_evidence.total_runs change",
                          actual, inv2)

    inv2 = copy.deepcopy(inv)
    inv2["summary"]["test_manifest_runs"] += 1
    expect_manifest_error("inventory summary.test_manifest_runs change",
                          actual, inv2)

    inv2 = copy.deepcopy(inv)
    inv2["execution_evidence"]["rules"][run_rule]["modules"] = ["bogus.py"]
    expect_manifest_error("inventory per-rule evidence module change",
                          actual, inv2)

    inv2 = copy.deepcopy(inv)
    inv2["summary"]["test_manifest_modules"] -= 1
    expect_manifest_error("inventory summary.test_manifest_modules change",
                          actual, inv2)

    return len(mutations)


def main():
    text = read(os.path.join(ROOT, "main.oxoflow"))
    inv = json.loads(read(INV_PATH))
    errors = check_inventory(inv, text)
    if errors:
        fail("inventory drift:\n  " + "\n  ".join(errors[:40]))
    errors = check_metadata(inv, text)
    if errors:
        fail("metadata drift:\n  " + "\n  ".join(errors))
    n_mut = mutation_self_tests(inv, text)
    manifest_info = check_manifest(inv)
    ev = inv.get("execution_evidence", {})
    msg = ("branch coverage inventory PASS: %d rules, %d executed by tests, "
           "%d static-only, %d drift mutations"
           % (len(inv.get("rules", [])), len(ev.get("rules", {})),
              len(inv.get("rules", [])) - len(ev.get("rules", {})), n_mut))
    if manifest_info:
        msg += (", manifest cross-check PASS (%d rules, %d runs, %d modules)"
                % (manifest_info["tests"], manifest_info["runs"],
                   manifest_info["modules"]))
    else:
        msg += ", manifest cross-check skipped (SAREK_EXECUTED_MANIFEST unset)"
    print(msg)


if __name__ == "__main__":
    main()
