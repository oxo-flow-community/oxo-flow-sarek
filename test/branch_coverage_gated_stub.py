#!/usr/bin/env python3
"""Deterministic stub tools for test/branch_coverage_gated_test.py.

Extends the shared phase-1 stub (branch_coverage_phase1_stub.py) with the
remaining gated-branch tool families (freebayes/vcffilter, bcftools
sort/mpileup/call/reheader/view/stats, joint-calling GATK tools, goleft
indexcov, MSIsensor2, CNVkit export, NGSCheckMate ncm.py).  Every call is
logged as JSON lines to $STUB_LOG; outputs carry provenance markers and
numeric/content fields so tests can assert argument fidelity and output
propagation.  These are TEST STUBS, not scientific implementations.
"""
import gzip
import io
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import branch_coverage_phase1_stub as p1  # noqa: E402


def eprint(msg):
    sys.stderr.write(msg + "\n")


def die(msg, code=1):
    eprint("STUB ERROR: " + msg)
    sys.exit(code)


def log_call(tool, args):
    path = os.environ.get("STUB_LOG", "")
    if not path:
        return
    rec = {"tool": tool, "argv": args, "cwd": os.getcwd()}
    with open(path, "a", encoding="utf-8") as fh:
        fh.write("CALL\t" + tool + "\t" + json.dumps(rec, sort_keys=True) + "\n")


def check_exit(tool):
    var = tool.upper().replace("-", "").replace(".", "") + "_EXIT"
    if os.environ.get(var, "") not in ("", "0"):
        die("injected failure for %s (%s=%s)" % (tool, var, os.environ[var]))
    if os.environ.get("STUB_EXIT", "") not in ("", "0"):
        die("injected failure for %s (STUB_EXIT=%s)" % (tool, os.environ["STUB_EXIT"]))


def action_for(tool, key):
    raw = os.environ.get(tool.upper() + "_OMIT", "")
    keys = [x.strip() for x in raw.split(",") if x.strip()]
    if "all" in keys or key in keys:
        return "omit"
    raw = os.environ.get(tool.upper() + "_EMPTY", "")
    keys = [x.strip() for x in raw.split(",") if x.strip()]
    if "all" in keys or key in keys:
        return "empty"
    return "write"


def omit(tool, key):
    return action_for(tool, key) == "omit"


def ensure_parent(path):
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)


def write_bytes(path, data):
    ensure_parent(path)
    with open(path, "wb") as fh:
        fh.write(data)


def write_text(path, text):
    ensure_parent(path)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)


def gz(data):
    buf = io.BytesIO()
    with gzip.GzipFile(fileobj=buf, mode="wb", mtime=0) as g:
        g.write(data.encode("utf-8") if isinstance(data, str) else data)
    return buf.getvalue()


def read_text(path):
    if not os.path.exists(path):
        die("input file does not exist: " + path)
    raw = open(path, "rb").read()
    if raw[:2] == b"\x1f\x8b":
        try:
            raw = gzip.decompress(raw)
        except Exception:
            pass
    return raw.decode("utf-8", "replace")


def write_or_omit(tool, key, path, data):
    act = action_for(tool, key)
    if act == "omit":
        return
    if act == "empty" or data is None:
        write_bytes(path, b"")
        return
    if isinstance(data, bytes):
        write_bytes(path, data)
    else:
        write_text(path, data)


def vcf_record(tag):
    return ("chr1\t101\t%s\tA\tG\t50\tPASS\tDP=20\tGT\t0/1\n" % tag)


def parse_opts(args, value_opts=(), flags=()):
    opts = {}
    pos = []
    vopts = set(x.lstrip("-") for x in value_opts)
    fl = set(x.lstrip("-") for x in flags)
    i = 0
    while i < len(args):
        a = args[i]
        if a == "--":
            pos.extend(args[i + 1:])
            break
        if a.startswith("--"):
            if "=" in a and not a.startswith("--resource"):
                k, v = a[2:].split("=", 1)
                opts.setdefault(k, []).append(v)
                i += 1
            else:
                k = a[2:]
                if k in fl:
                    opts.setdefault(k, []).append("true")
                    i += 1
                elif i + 1 < len(args):
                    opts.setdefault(k, []).append(args[i + 1])
                    i += 2
                else:
                    opts.setdefault(k, []).append("true")
                    i += 1
        elif a.startswith("-") and len(a) > 1 and a != "-":
            k = a[1:]
            if k in vopts:
                if i + 1 < len(args):
                    opts.setdefault(k, []).append(args[i + 1])
                    i += 2
                else:
                    opts.setdefault(k, []).append("true")
                    i += 1
            else:
                opts.setdefault(k, []).append("true")
                i += 1
        else:
            pos.append(a)
            i += 1
    return opts, pos


def last(opts, key, default=None):
    vals = opts.get(key)
    return vals[-1] if vals else default


def freebayes(args):
    log_call("freebayes", args)
    check_exit("freebayes")
    opts, pos = parse_opts(args, value_opts=("-f", "--fasta",
                                             "--min-alternate-fraction",
                                             "--min-mapping-quality",
                                             "--min-repeat-entropy",
                                             "--min-alternate-count"),
                           flags=("--pooled-continuous", "--genotype-qualities",
                                  "--report-genotype-likelihood-max",
                                  "--allele-balance-priors-off"))
    fasta = last(opts, "f") or last(opts, "fasta")
    if not fasta or not os.path.isfile(fasta):
        die("freebayes: missing -f reference FASTA: %r" % fasta)
    if not pos:
        die("freebayes: no input BAM")
    for b in pos:
        if not os.path.isfile(b):
            die("freebayes: missing input BAM: " + b)
    body = "##fileformat=VCFv4.2\n"
    body += "##source=STUB:freebayes\tinputs=%d\tfasta=%s\n" % (
        len(pos), os.path.basename(fasta))
    body += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n"
    body += vcf_record("freebayes_var")
    sys.stdout.write(body)
    sys.stdout.flush()


def vcffilter(args):
    log_call("vcffilter", args)
    check_exit("vcffilter")
    opts, pos = parse_opts(args, value_opts=("--info-filter",))
    expr = last(opts, "info-filter")
    if not expr:
        die("vcffilter: --info-filter missing")
    if not pos:
        die("vcffilter: missing input VCF")
    text = read_text(pos[-1])
    if "vcf" not in args:
        pass
    lines = [l for l in text.splitlines() if not l.startswith("##source=STUB:vcffilter")]
    out = []
    inserted = False
    for l in lines:
        out.append(l)
        if l.startswith("#CHROM") and not inserted:
            out.insert(len(out) - 1,
                       "##source=STUB:vcffilter\tinfo_filter=%s\tinput=%s"
                       % (expr, os.path.basename(pos[-1])))
            inserted = True
    if not inserted:
        out.insert(0, "##source=STUB:vcffilter\tinfo_filter=%s" % expr)
    out.append("chr1\t101\tfiltered_var\tA\tG\t50\tPASS\tFILTER_EXPR=%s\tGT\t0/1"
               % expr.replace("\t", " "))
    if action_for("vcffilter", "output") != "write":
        return
    sys.stdout.write("\n".join(out) + "\n")
    sys.stdout.flush()


def bcftools(args):
    log_call("bcftools", args)
    check_exit("bcftools")
    if not args:
        die("bcftools: empty argv")
    sub = args[0]
    rest = args[1:]
    opts, pos = parse_opts(rest, value_opts=(
        "--fasta-ref", "--samples", "--output-file", "--output", "--temp-dir",
        "--output-type", "-O", "-o", "-i", "-T"), flags=("--no-version", "--multiallelic-caller"))
    if sub == "mpileup":
        ref = last(opts, "fasta-ref")
        if not ref or not os.path.isfile(ref):
            die("bcftools mpileup: --fasta-ref missing: %r" % ref)
        if not pos or not os.path.isfile(pos[-1]):
            die("bcftools mpileup: missing input alignment: %r" % pos)
        out = "##fileformat=VCFv4.2\n"
        out += "##source=STUB:bcftools:mpileup\tfasta=%s\tinput=%s\n" % (
            os.path.basename(ref), os.path.basename(pos[-1]))
        out += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n"
        out += vcf_record("mpileup_var")
        sys.stdout.write(out)
        sys.stdout.flush()
    elif sub == "call":
        text = sys.stdin.read()
        hdr = "##source=STUB:bcftools:call\tmultiallelic=%s" % (
            "true" if "--multiallelic-caller" in rest else "false")
        out = []
        for l in text.splitlines():
            out.append(l)
            if l.startswith("#CHROM"):
                out.insert(len(out) - 1, hdr)
        sys.stdout.write("\n".join(out) + "\n")
        sys.stdout.flush()
    elif sub == "reheader":
        samples_file = last(opts, "samples")
        if not samples_file or not os.path.isfile(samples_file):
            die("bcftools reheader: --samples file missing: %r" % samples_file)
        names = [x.strip() for x in open(samples_file, encoding="utf-8").read().splitlines() if x.strip()]
        if len(names) != 1:
            die("bcftools reheader: expected one sample name, got %r" % names)
        text = sys.stdin.read()
        out = []
        for l in text.splitlines():
            out.append(l)
            if l.startswith("#CHROM"):
                out.insert(len(out) - 1, "##sample=%s" % names[0])
        sys.stdout.write("\n".join(out) + "\n")
        sys.stdout.flush()
    elif sub == "view":
        out_path = last(opts, "output-file") or last(opts, "output") or last(opts, "o")
        expr = last(opts, "i")
        text = sys.stdin.read()
        out = []
        for l in text.splitlines():
            out.append(l)
            if l.startswith("#CHROM"):
                out.insert(len(out) - 1,
                           "##source=STUB:bcftools:view\tfilter=%s" % (expr or ""))
        body = "\n".join(out) + "\n"
        if out_path and out_path != "-":
            act = action_for("bcftools", "output")
            if act != "omit":
                if act == "empty":
                    write_bytes(out_path, b"")
                else:
                    otype = last(opts, "output-type") or last(opts, "O") or "z"
                    if otype == "z":
                        write_bytes(out_path, gz(body))
                    elif otype == "v":
                        write_bytes(out_path, body.encode())
                    else:
                        write_bytes(out_path, gz(body))
        elif action_for("bcftools", "output") == "write":
            sys.stdout.write(body)
            sys.stdout.flush()
    elif sub == "stats":
        if not pos:
            die("bcftools stats: missing input VCF")
        text = read_text(pos[-1])
        n = len([l for l in text.splitlines() if l and not l.startswith("#")])
        sample = "unknown"
        for l in text.splitlines():
            if l.startswith("##sample="):
                sample = l.split("=", 1)[1].strip()
        out = (
            "STUB:bcftools:stats\tinput=%s\tsample=%s\n"
            "SN\t0\tnumber of samples:\t1\n"
            "SN\t0\tnumber of records:\t%d\n"
            "TSTV\t0\t12\t4\t3.0\n" % (os.path.basename(pos[-1]), sample, n)
        )
        if action_for("bcftools", "stats") != "write":
            return
        sys.stdout.write(out)
        sys.stdout.flush()
    elif sub == "sort":
        out_path = last(opts, "output") or last(opts, "o")
        if not out_path:
            die("bcftools sort: --output missing")
        if not pos:
            die("bcftools sort: missing input VCF")
        text = read_text(pos[-1])
        if "##source=STUB:bcftools:sort" not in text:
            lines = text.splitlines()
            lines.insert(1, "##source=STUB:bcftools:sort\tinput=%s"
                         % os.path.basename(pos[-1]))
            text = "\n".join(lines) + "\n"
        tmp = last(opts, "temp-dir")
        if tmp and not os.path.isdir(tmp):
            die("bcftools sort: --temp-dir missing: " + tmp)
        write_or_omit("bcftools", "output", out_path, gz(text))
    else:
        die("bcftools stub: unsupported subcommand " + sub)


def gatk(args):
    log_call("gatk", args)
    check_exit("gatk")
    subs = ("HaplotypeCaller", "BaseRecalibrator", "ApplyBQSR",
            "GatherBQSRReports", "GenotypeGVCFs", "VariantRecalibrator",
            "ApplyVQSR", "Mutect2")
    sub = None
    idx = None
    for i, a in enumerate(args):
        if a in subs:
            sub = a
            idx = i
            break
    if sub is None:
        die("gatk stub: unknown subcommand in argv: %r" % (args,))
    rest = args[idx + 1:]
    opts, pos = parse_opts(
        rest,
        value_opts=("input", "output", "reference", "dbsnp", "tmp-dir",
                    "pcr-indel-model", "bqsr-recal-file", "intervals",
                    "tranches-file", "recal-file", "truth-sensitivity-filter-level",
                    "variant", "f1r2-tar-gz", "stats", "alleles",
                    "R", "I", "O", "ERC", "normal", "L", "mode"),
        flags=("java-options", "genomicsdb-shared-posixfs-optimizations"))
    if sub == "HaplotypeCaller":
        inp = last(opts, "input") or last(opts, "I")
        out = last(opts, "output") or last(opts, "O")
        if not inp or not os.path.isfile(inp):
            die("HaplotypeCaller: missing --input: %r" % inp)
        if not out:
            die("HaplotypeCaller: missing --output")
        body = "##fileformat=VCFv4.2\n"
        body += ("##source=STUB:gatk:HaplotypeCaller\tinput=%s\tpcr_indel_model=%s"
                 "\tdbsnp=%s\tERC=%s\tintervals=%s\n" % (
                     os.path.basename(inp), last(opts, "pcr-indel-model"),
                     os.path.basename(last(opts, "dbsnp") or ""),
                     last(opts, "ERC") or "",
                     os.path.basename(last(opts, "intervals") or "-")))
        body += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n"
        body += vcf_record("hc_var")
        write_or_omit("gatk", "hc_vcf", out, gz(body))
        write_or_omit("gatk", "hc_tbi", out + ".tbi",
                      "STUB:gatk:HaplotypeCaller:tbi\tinput=%s\n" % os.path.basename(inp))
    elif sub == "BaseRecalibrator":
        inp = last(opts, "input") or last(opts, "I")
        out = last(opts, "output") or last(opts, "O")
        if not inp or not os.path.isfile(inp):
            die("BaseRecalibrator: missing --input")
        if not out:
            die("BaseRecalibrator: missing --output")
        sites = opts.get("known-sites", [])
        for s in sites:
            if not os.path.isfile(s):
                die("BaseRecalibrator: missing known site: " + s)
        body = ("STUB:gatk:BaseRecalibrator\tinput=%s\tknown_sites=%d\tintervals=%s\n"
                % (os.path.basename(inp), len(sites),
                   os.path.basename(last(opts, "intervals") or "-")))
        write_or_omit("gatk", "recal_table", out, body)
    elif sub == "ApplyBQSR":
        inp = last(opts, "input") or last(opts, "I")
        out = last(opts, "output") or last(opts, "O")
        recal = last(opts, "bqsr-recal-file")
        if not inp or not os.path.isfile(inp):
            die("ApplyBQSR: missing --input")
        if not recal or not os.path.isfile(recal):
            die("ApplyBQSR: missing --bqsr-recal-file")
        if not out:
            die("ApplyBQSR: missing --output")
        body = ("STUB:gatk:ApplyBQSR\tinput=%s\trecal=%s\tintervals=%s\n"
                % (os.path.basename(inp), os.path.basename(recal),
                   os.path.basename(last(opts, "intervals") or "-")))
        write_or_omit("gatk", "apply", out, body)
    elif sub == "GatherBQSRReports":
        inputs = opts.get("input", [])
        out = last(opts, "output")
        if not inputs:
            die("GatherBQSRReports: no --input reports")
        for p in inputs:
            if not os.path.isfile(p):
                die("GatherBQSRReports: missing input: " + p)
        if not out:
            die("GatherBQSRReports: missing --output")
        body = ("STUB:gatk:GatherBQSRReports\tinputs=%d\tnames=%s\n"
                % (len(inputs), ",".join(os.path.basename(x) for x in inputs)))
        write_or_omit("gatk", "gather", out, body)
    elif sub == "GenotypeGVCFs":
        var = last(opts, "variant") or ""
        if not var.startswith("gendb://"):
            die("GenotypeGVCFs: expected gendb:// workspace: %r" % var)
        ws = var[len("gendb://"):]
        if not os.path.isfile(os.path.join(ws, "callset.json")):
            die("GenotypeGVCFs: workspace callset.json missing: " + ws)
        out = last(opts, "output")
        if not out:
            die("GenotypeGVCFs: missing --output")
        body = "##fileformat=VCFv4.2\n"
        body += ("##source=STUB:gatk:GenotypeGVCFs\tworkspace=%s\tdbsnp=%s"
                 "\tshared_posixfs=%s\tintervals=%s\n" % (
                     os.path.basename(ws),
                     os.path.basename(last(opts, "dbsnp") or ""),
                     last(opts, "genomicsdb-shared-posixfs-optimizations") or "",
                     os.path.basename(last(opts, "intervals") or "-")))
        body += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n"
        body += vcf_record("genotype_var")
        write_or_omit("gatk", "output", out, gz(body))
        write_or_omit("gatk", "tbi", out + ".tbi",
                      "STUB:gatk:GenotypeGVCFs:tbi\tworkspace=%s\n" % os.path.basename(ws))
    elif sub == "VariantRecalibrator":
        var = last(opts, "variant")
        if not var or not os.path.isfile(var):
            die("VariantRecalibrator: missing --variant: %r" % var)
        out = last(opts, "output")
        tranches = last(opts, "tranches-file")
        if not out or not tranches:
            die("VariantRecalibrator: missing --output/--tranches-file")
        resources = []
        for k, vals in opts.items():
            if k.startswith("resource:"):
                resources.append((k, vals[-1]))
        for k, v in resources:
            if not os.path.isfile(v):
                die("VariantRecalibrator: missing resource %s: %s" % (k, v))
        mode = last(opts, "mode") or ("INDEL" if "indel" in out.lower() else "SNP")
        body = ("STUB:gatk:VariantRecalibrator\tmode=%s\tvariant=%s\tresources=%d\t%s\n"
                % (mode, os.path.basename(var), len(resources),
                   ";".join("%s=%s" % (k.split(",", 1)[0],
                                        os.path.basename(v)) for k, v in resources)))
        write_or_omit("gatk", "recal", out, body)
        write_or_omit("gatk", "recal_idx", out + ".idx",
                      "STUB:gatk:VariantRecalibrator:idx\tmode=%s\n" % mode)
        write_or_omit("gatk", "tranches", tranches,
                      "STUB:gatk:VariantRecalibrator:tranches\tmode=%s\n" % mode)
    elif sub == "ApplyVQSR":
        var = last(opts, "variant")
        recal = last(opts, "recal-file")
        tranches = last(opts, "tranches-file")
        out = last(opts, "output")
        if not var or not os.path.isfile(var):
            die("ApplyVQSR: missing --variant: %r" % var)
        if not recal or not os.path.isfile(recal):
            die("ApplyVQSR: missing --recal-file: %r" % recal)
        if not tranches or not os.path.isfile(tranches):
            die("ApplyVQSR: missing --tranches-file: %r" % tranches)
        if not out:
            die("ApplyVQSR: missing --output")
        mode = last(opts, "mode") or "SNP"
        body = "##fileformat=VCFv4.2\n"
        body += ("##source=STUB:gatk:ApplyVQSR\tmode=%s\tvariant=%s\ttsl=%s"
                 "\ttranches=%s\trecal=%s\n" % (
                     mode, os.path.basename(var),
                     last(opts, "truth-sensitivity-filter-level") or "",
                     os.path.basename(tranches), os.path.basename(recal)))
        body += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n"
        body += vcf_record("applyvqsr_var")
        write_or_omit("gatk", "output", out, gz(body))
        write_or_omit("gatk", "tbi", out + ".tbi",
                      "STUB:gatk:ApplyVQSR:tbi\tmode=%s\n" % mode)
    elif sub == "Mutect2":
        inp = last(opts, "I") or last(opts, "input")
        ref = last(opts, "R") or last(opts, "reference")
        out = last(opts, "O") or last(opts, "output")
        f1r2 = last(opts, "f1r2-tar-gz")
        stats = last(opts, "stats")
        alleles = last(opts, "alleles")
        if not inp or not os.path.isfile(inp):
            die("Mutect2: missing -I input: %r" % inp)
        if not ref or not os.path.isfile(ref):
            die("Mutect2: missing -R reference: %r" % ref)
        if not out or not f1r2 or not stats:
            die("Mutect2: missing -O/--f1r2-tar-gz/--stats")
        if alleles and not os.path.isfile(alleles):
            die("Mutect2: --alleles file missing: " + alleles)
        normal = last(opts, "normal")
        body = "##fileformat=VCFv4.2\n"
        body += ("##source=STUB:gatk:Mutect2\tinput=%s\talleles=%s\tnormal=%s\n"
                 % (os.path.basename(inp),
                    os.path.basename(alleles) if alleles else "none",
                    normal or "none"))
        body += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n"
        body += vcf_record("mutect2_var")
        write_or_omit("gatk", "vcf", out, gz(body))
        write_or_omit("gatk", "tbi", out + ".tbi",
                      "STUB:gatk:Mutect2:tbi\tinput=%s\n" % os.path.basename(inp))
        write_or_omit("gatk", "f1r2", f1r2,
                      gz("STUB:gatk:Mutect2:f1r2\tinput=%s\n" % os.path.basename(inp)))
        write_or_omit("gatk", "stats", stats,
                      "STUB:gatk:Mutect2:stats\tinput=%s\n" % os.path.basename(inp))


def goleft(args):
    log_call("goleft_indexcov", args)
    check_exit("goleft")
    opts, pos = parse_opts(args, value_opts=("--fai", "--directory"))
    fai = last(opts, "fai")
    directory = last(opts, "directory")
    if not fai or not os.path.isfile(fai):
        die("goleft indexcov: --fai missing: %r" % fai)
    if not directory:
        die("goleft indexcov: --directory missing")
    bams = [p for p in pos if p.endswith(".bam")]
    if not bams:
        die("goleft indexcov: no bam inputs")
    for b in bams:
        if not os.path.isfile(b):
            die("goleft indexcov: missing bam: " + b)
    ensure_dir(directory)
    bed = os.path.join(directory, "indexcov-indexcov.bed.gz")
    body = ("STUB:goleft:indexcov\tfai=%s\tbams=%d\tnames=%s\n"
            % (os.path.basename(fai), len(bams),
               ",".join(sorted(os.path.basename(b) for b in bams))))
    write_or_omit("goleft", "bed", bed, gz(body))
    write_or_omit("goleft", "tbi", bed + ".tbi",
                  "STUB:goleft:indexcov:tbi\tbams=%d\n" % len(bams))


def ensure_dir(path):
    if path:
        os.makedirs(path, exist_ok=True)


def msisensor2(args):
    log_call("msisensor2", args)
    check_exit("msisensor2")
    if not args or args[0] != "msi":
        die("msisensor2 stub: expected msi subcommand: %r" % (args,))
    opts, pos = parse_opts(args[1:], value_opts=("-b", "-c", "-M", "-t", "-o"),
                           flags=("-E",))
    models = last(opts, "M")
    tumor = last(opts, "t")
    out = last(opts, "o")
    threads = last(opts, "b")
    cov = last(opts, "c")
    if not models or not os.path.isdir(models):
        die("msisensor2: -M models dir missing: %r" % models)
    if not tumor or not os.path.isfile(tumor):
        die("msisensor2: -t tumor missing: %r" % tumor)
    if not out:
        die("msisensor2: -o output prefix missing")
    body = ("STUB:msisensor2\tthreads=%s\tcoverage=%s\tmodels=%s\ttumor=%s\ttype=%s\n"
            % (threads, cov, os.path.basename(models), os.path.basename(tumor), "base"))
    write_or_omit("msisensor2", "output", out, body)
    write_or_omit("msisensor2", "dis", out + "_dis",
                  body.replace("type=base", "type=dis"))
    write_or_omit("msisensor2", "somatic", out + "_somatic",
                  body.replace("type=base", "type=somatic"))


def tiddit(args):
    log_call("tiddit", args)
    check_exit("tiddit")
    opts, pos = parse_opts(args, value_opts=("-o", "--ref", "--bam", "--threads", "-t"),
                           flags=("--sv", "--skip_assembly", "--skip-assembly"))
    out = last(opts, "o")
    ref = last(opts, "ref")
    bam = last(opts, "bam")
    if not out:
        die("tiddit: -o prefix missing")
    if not ref or not os.path.isfile(ref):
        die("tiddit: --ref missing: %r" % ref)
    if not bam or not os.path.isfile(bam):
        die("tiddit: --bam missing: %r" % bam)
    vcf = "##fileformat=VCFv4.2\n"
    vcf += "##source=STUB:tiddit:sv\tbam=%s\tref=%s\tthreads=%s\tskip_assembly=%s\n" % (
        os.path.basename(bam), os.path.basename(ref), last(opts, "threads"),
        "true" if ("--skip_assembly" in args or "--skip-assembly" in args) else "false")
    vcf += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    vcf += "chr1\t101\ttiddit_var\tN\t<DEL>\t50\tPASS\tSVTYPE=DEL\n"
    write_or_omit("tiddit", "vcf", out + ".vcf", vcf)
    write_or_omit("tiddit", "ploidies", out + ".ploidies.tab",
                  "STUB:tiddit:ploidies\tbam=%s\tchroms=1\n" % os.path.basename(bam))


def cnvkit(args):
    log_call("cnvkit.py", args)
    check_exit("cnvkit")
    if len(args) < 2 or args[0] != "export" or args[1] != "vcf":
        die("cnvkit stub: expected export vcf: %r" % (args,))
    opts, pos = parse_opts(args[2:], value_opts=("-o", "--output"))
    inp = pos[-1] if pos else None
    out = last(opts, "o") or last(opts, "output")
    if not inp or not os.path.isfile(inp):
        die("cnvkit export vcf: missing input cns: %r" % inp)
    if not out:
        die("cnvkit export vcf: missing -o")
    body = ("##fileformat=VCFv4.2\n"
            "##source=STUB:cnvkit:export\tinput=%s\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr1\t101\tcnvkit_call\tN\t<DUP>\t50\tPASS\tSVTYPE=CNV\n"
            % os.path.basename(inp))
    write_or_omit("cnvkit", "output", out, body)


def ncm(args):
    log_call("ncm.py", args)
    check_exit("ncm")
    opts, pos = parse_opts(args, value_opts=("-d", "-bed", "-O", "-N"), flags=("-V",))
    vdir = last(opts, "d")
    bed = last(opts, "bed")
    outdir = last(opts, "O")
    prefix = last(opts, "N")
    if not vdir or not os.path.isdir(vdir):
        die("ncm.py: -d dir missing: %r" % vdir)
    if not bed or not os.path.isfile(bed):
        die("ncm.py: -bed missing: %r" % bed)
    if not outdir or not prefix:
        die("ncm.py: -O/-N missing")
    ref = os.environ.get("NCM_REF", "")
    if not ref or not os.path.isfile(ref):
        die("ncm.py: NCM_REF reference missing: %r" % ref)
    vcfs = sorted(f for f in os.listdir(vdir) if f.endswith(".vcf"))
    if not vcfs:
        die("ncm.py: no VCFs in -d dir: " + vdir)
    ensure_dir(outdir)
    write_or_omit("ncm", "corr", os.path.join(outdir, prefix + "_corr_matrix.txt"),
                  "STUB:ncm:corr\tbed=%s\tvcfs=%d\t%s\n"
                  % (os.path.basename(bed), len(vcfs), ",".join(vcfs)))
    write_or_omit("ncm", "matched", os.path.join(outdir, prefix + "_matched.txt"),
                  "STUB:ncm:matched\tvcfs=%d\n" % len(vcfs))
    write_or_omit("ncm", "all", os.path.join(outdir, prefix + "_all.txt"),
                  "STUB:ncm:all\tvcfs=%d\n" % len(vcfs))


def main():
    if len(sys.argv) >= 2 and os.path.basename(sys.argv[0]).startswith("branch_coverage_gated_stub"):
        tool = sys.argv[1]
        args = sys.argv[2:]
    else:
        tool = os.path.basename(sys.argv[0])
        args = sys.argv[1:]
    if tool in ("samtools", "vcftools", "tabix", "bgzip"):
        # Delegate to the shared phase-1 stub after an explicit exit check.
        check_exit(tool)
        {"samtools": p1.samtools, "vcftools": p1.vcftools,
         "tabix": p1.tabix, "bgzip": p1.bgzip}[tool](args)
    elif tool == "freebayes":
        freebayes(args)
    elif tool == "vcffilter":
        vcffilter(args)
    elif tool == "bcftools":
        bcftools(args)
    elif tool == "gatk":
        gatk(args)
    elif tool == "goleft":
        goleft(args)
    elif tool == "msisensor2":
        msisensor2(args)
    elif tool == "tiddit":
        tiddit(args)
    elif tool == "cnvkit.py":
        cnvkit(args)
    elif tool == "ncm.py":
        ncm(args)
    else:
        die("unknown gated stub tool: " + tool)


if __name__ == "__main__":
    main()
