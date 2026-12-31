#!/usr/bin/env python3
"""Deterministic stub tools for test/branch_coverage_phase1_test.py.

The stub is invoked through generated wrappers in a temporary PATH directory
(either as a symlink/wrapper named after the tool or with the tool name as the
first argument).  It records every call (tool + argv + KERAS_BACKEND) to
$STUB_LOG and emits small deterministic outputs that carry provenance markers
so tests can assert argument wiring and output propagation.

Failure/missing/empty injection is controlled by environment variables:
  <TOOL>_EXIT=1                 exit nonzero before producing outputs
  <TOOL>_OMIT=<key[,key]>       exit 0 without writing the named outputs
  <TOOL>_EMPTY=<key[,key]>      exit 0 writing zero-byte named outputs
Tools: bwa, bwa-mem2, samtools, gatk, fgbio, snpEff, bgzip, tabix, bcftools,
vcftools, mosdepth.  These are TEST STUBS, not scientific implementations.
"""
import gzip
import io
import json
import os
import sys


def eprint(msg):
    sys.stderr.write(msg + "\n")


def die(msg, code=1):
    eprint("STUB ERROR: " + msg)
    sys.exit(code)


def action_for(prefix, key):
    """Return 'write', 'omit', or 'empty' for an output key."""
    omit = os.environ.get(prefix + "_OMIT", "")
    empty = os.environ.get(prefix + "_EMPTY", "")
    omits = [x.strip() for x in omit.split(",") if x.strip()]
    empties = [x.strip() for x in empty.split(",") if x.strip()]
    if "all" in omits or key in omits:
        return "omit"
    if "all" in empties or key in empties:
        return "empty"
    return "write"


def check_exit(tool):
    var = tool.upper().replace("-", "") + "_EXIT"
    if os.environ.get(var, "") not in ("", "0"):
        # Accept one generic override too.
        die("injected failure for %s (%s=%s)" % (tool, var, os.environ[var]))
    if os.environ.get("STUB_EXIT", "") not in ("", "0"):
        die("injected failure for %s (STUB_EXIT=%s)" % (tool, os.environ["STUB_EXIT"]))


def log_call(tool, args):
    path = os.environ.get("STUB_LOG", "")
    if not path:
        return
    rec = {
        "tool": tool,
        "argv": args,
        "keras": os.environ.get("KERAS_BACKEND", ""),
        "cwd": os.getcwd(),
    }
    with open(path, "a", encoding="utf-8") as fh:
        fh.write("CALL\t" + tool + "\t" + json.dumps(rec, sort_keys=True) + "\n")


def ensure_parent(path):
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)


def write_text(path, text, binary=False):
    ensure_parent(path)
    mode = "wb" if binary else "w"
    if binary:
        with open(path, mode) as fh:
            fh.write(text)
    else:
        with open(path, mode, encoding="utf-8") as fh:
            fh.write(text)


def write_output(path, data, prefix, key):
    """Write bytes/str honoring prefix_OMIT/prefix_EMPTY for key."""
    act = action_for(prefix, key)
    if act == "omit":
        return
    if act == "empty":
        write_text(path, b"" if isinstance(data, bytes) else "", binary=isinstance(data, bytes))
        return
    write_text(path, data, binary=isinstance(data, bytes))


def maybe_stdout(data, prefix, key):
    act = action_for(prefix, key)
    if act == "omit":
        return
    if act == "empty":
        return
    if isinstance(data, bytes):
        sys.stdout.buffer.write(data)
        sys.stdout.buffer.flush()
    else:
        sys.stdout.write(data)
        sys.stdout.flush()


def read_input_bytes(path):
    if not os.path.exists(path):
        die("input file does not exist: " + path)
    with open(path, "rb") as fh:
        raw = fh.read()
    if path.endswith(".gz") or raw[:2] == b"\x1f\x8b":
        try:
            return gzip.decompress(raw)
        except Exception:
            return raw
    return raw


def read_input_text(path):
    return read_input_bytes(path).decode("utf-8", "replace")


def parse_gatk(args):
    """Locate GATK subcommand and parse long options (lists for repeats)."""
    subs = ("MarkDuplicates", "BaseRecalibrator", "ApplyBQSR",
            "HaplotypeCaller", "CNNScoreVariants")
    sub = None
    sub_idx = None
    for i, a in enumerate(args):
        if a in subs:
            sub = a
            sub_idx = i
            break
    if sub is None:
        die("gatk stub: unknown subcommand in argv: %r" % (args,))
    opts = {}
    i = sub_idx + 1
    while i < len(args):
        a = args[i]
        if a.startswith("--"):
            if "=" in a:
                k, v = a[2:].split("=", 1)
                opts.setdefault(k, []).append(v)
                i += 1
            else:
                k = a[2:]
                if i + 1 < len(args) and not args[i + 1].startswith("--"):
                    opts.setdefault(k, []).append(args[i + 1])
                    i += 2
                else:
                    opts.setdefault(k, []).append("true")
                    i += 1
        else:
            i += 1
    return sub, opts


def opt(opts, name, default=None):
    vals = opts.get(name)
    if not vals:
        return default
    return vals[-1]


def gatk(args):
    log_call("gatk", args)
    check_exit("gatk")
    sub, opts = parse_gatk(args)
    if sub == "MarkDuplicates":
        inp = opt(opts, "INPUT")
        out = opt(opts, "OUTPUT")
        metrics = opt(opts, "METRICS_FILE")
        if not inp or not out or not metrics:
            die("MarkDuplicates requires --INPUT/--OUTPUT/--METRICS_FILE")
        read_input_bytes(inp)
        create_index = str(opt(opts, "CREATE_INDEX", "false")).lower() == "true"
        bam_text = (
            "STUB:gatk:MarkDuplicates\tinput=%s\tremove_duplicates=%s\t"
            "validation=%s\tcreate_index=%s\n"
            % (os.path.basename(inp), opt(opts, "REMOVE_DUPLICATES"),
               opt(opts, "VALIDATION_STRINGENCY"), str(create_index).lower())
        )
        metrics_text = (
            "## METRICS CLASS\tpicard.sam.DuplicationMetrics\n"
            "STUB:gatk:MarkDuplicates:metrics\tinput=%s\n"
            "LIBRARY\tUNPAIRED_READS_EXAMINED\tUNPAIRED_READ_DUPLICATES\tPERCENT_DUPLICATION\n"
            "%s\t10\t1\t0.1\n" % (os.path.basename(inp), os.path.basename(inp))
        )
        write_output(out, bam_text, "GATK", "md_bam")
        write_output(metrics, metrics_text, "GATK", "md_metrics")
        if create_index:
            bai = out[:-4] + ".bai" if out.endswith(".bam") else out + ".bai"
            write_output(bai, "STUB:gatk:MarkDuplicates:index\tinput=%s\n" % os.path.basename(inp),
                         "GATK", "md_bai")
    elif sub == "BaseRecalibrator":
        inp = opt(opts, "input")
        out = opt(opts, "output")
        if not inp or not out:
            die("BaseRecalibrator requires --input/--output")
        read_input_bytes(inp)
        sites = opts.get("known-sites", [])
        table = (
            "#:GATKTable:Arguments\tBaseRecalibrator\tknown_sites=%d\n"
            "#:GATKTable:RecalTable0\tinput=%s\tknown_sites=%s\n"
            "STUB:gatk:BaseRecalibrator\tinput=%s\tpcr_indel_model=%s\n"
            % (len(sites), os.path.basename(inp),
               ",".join(os.path.basename(s) for s in sites),
               os.path.basename(inp), opt(opts, "pcr-indel-model"))
        )
        write_output(out, table, "GATK", "recal_table")
    elif sub == "ApplyBQSR":
        inp = opt(opts, "input")
        recal = opt(opts, "bqsr-recal-file")
        out = opt(opts, "output")
        if not inp or not recal or not out:
            die("ApplyBQSR requires --input/--output/--bqsr-recal-file")
        read_input_bytes(inp)
        read_input_bytes(recal)
        payload = (
            "STUB:gatk:ApplyBQSR\tinput=%s\trecal=%s\tobi=%s\n"
            % (os.path.basename(inp), os.path.basename(recal), opt(opts, "OBI"))
        )
        if out == "/dev/stdout":
            maybe_stdout(payload, "GATK", "apply")
        else:
            write_output(out, payload, "GATK", "apply")
    elif sub == "HaplotypeCaller":
        inp = opt(opts, "input")
        out = opt(opts, "output")
        if not inp or not out:
            die("HaplotypeCaller requires --input/--output")
        read_input_bytes(inp)
        vcf = (
            "##fileformat=VCFv4.2\n"
            "##source=STUB:gatk:HaplotypeCaller\n"
            "##contig=<ID=chr1,length=8>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n"
            "chr1\t101\tHC_%s\tA\tG\t99\tPASS\tPCR_INDEL_MODEL=%s;DBSNP=%s\tGT\t0/1\n"
            % (os.path.basename(inp), opt(opts, "pcr-indel-model", "NONE"),
               os.path.basename(opt(opts, "dbsnp", "none")))
        )
        gz = gzip.compress(vcf.encode("utf-8"))
        write_output(out, gz, "GATK", "hc_vcf")
        write_output(out + ".tbi", "STUB:gatk:HaplotypeCaller:tbi\tinput=%s\n" % os.path.basename(inp),
                     "GATK", "hc_tbi")
    elif sub == "CNNScoreVariants":
        inp = opt(opts, "variant")
        out = opt(opts, "output")
        if not inp or not out:
            die("CNNScoreVariants requires --variant/--output")
        read_input_bytes(inp)
        vcf = (
            "##fileformat=VCFv4.2\n"
            "##source=STUB:gatk:CNNScoreVariants\n"
            "##contig=<ID=chr1,length=8>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n"
            "chr1\t101\tCNN_%s\tA\tG\t99\tPASS\tCNN_1D_SCORE=0.99;KERAS=%s\tGT\t0/1\n"
            % (os.path.basename(inp), os.environ.get("KERAS_BACKEND", ""))
        )
        gz = gzip.compress(vcf.encode("utf-8"))
        write_output(out, gz, "GATK", "cnn_vcf")
        write_output(out + ".tbi", "STUB:gatk:CNNScoreVariants:tbi\tinput=%s\n" % os.path.basename(inp),
                     "GATK", "cnn_tbi")


def parse_generic(args, value_opts=(), flags=()):
    opts = {}
    pos = []
    vopts = set(x.lstrip("-") for x in value_opts)
    fl = set(x.lstrip("-") for x in flags)
    i = 0
    while i < len(args):
        a = args[i]
        if a.startswith("--"):
            if "=" in a:
                k, v = a[2:].split("=", 1)
                opts.setdefault(k, []).append(v)
                i += 1
            elif a[2:] in fl:
                opts.setdefault(a[2:], []).append("true")
                i += 1
            elif a[2:] in vopts:
                k = a[2:]
                if i + 1 < len(args):
                    opts.setdefault(k, []).append(args[i + 1])
                    i += 2
                else:
                    opts.setdefault(k, []).append("true")
                    i += 1
            else:
                k = a[2:]
                if i + 1 < len(args):
                    opts.setdefault(k, []).append(args[i + 1])
                    i += 2
                else:
                    opts.setdefault(k, []).append("true")
                    i += 1
        elif a.startswith("-") and len(a) > 1 and a != "-":
            # short option; handle compact flags like -bS / -Ch as flags
            k = a[1:]
            if k in fl:
                opts.setdefault(k, []).append("true")
                i += 1
            elif k in vopts:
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


def samtools(args):
    log_call("samtools", args)
    check_exit("samtools")
    if not args:
        die("samtools stub: empty argv")
    sub = args[0]
    rest = args[1:]
    if sub == "bam2fq":
        opts, pos = parse_generic(rest, value_opts=("-T", "-@"), flags=())
        if not pos:
            die("bam2fq requires input BAM")
        inp = pos[-1]
        read_input_bytes(inp)
        text = (
            "@READ_%s\tSTUB:samtools:bam2fq\tRX:Z:AAAA\nACGTACGT\n+\nIIIIIIII\n"
            % os.path.basename(inp)
        )
        maybe_stdout(text, "SAMTOOLS", "bam2fq")
    elif sub == "view":
        opts, pos = parse_generic(rest, value_opts=("-o", "-T", "-O", "@", "--reference"),
                                  flags=("write-index", "b", "C", "h", "S", "bS", "Ch", "c", "H"))
        inp = pos[-1] if pos else "-"
        if inp == "-":
            raw = sys.stdin.buffer.read()
        else:
            raw = read_input_bytes(inp)
        out = None
        vals = opts.get("o") or opts.get("output")
        if vals:
            out = vals[-1]
        else:
            out = "/dev/stdout"
        text = (
            "STUB:samtools:view\tinput=%s\twrite_index=%s\topts=%s\n"
            % (inp, "true" if "write-index" in opts else "false",
               " ".join(rest))
        )
        if raw:
            text += raw.decode("utf-8", "replace")
        if "##idx##" in out:
            out_path, idx_path = out.split("##idx##", 1)
            write_output(out_path, text, "SAMTOOLS", "view_out")
            write_output(idx_path, "STUB:samtools:view_index\tinput=%s\toutput=%s\n"
                         % (inp, os.path.basename(out_path)),
                         "SAMTOOLS", "view_idx")
        elif out == "/dev/stdout":
            maybe_stdout(text, "SAMTOOLS", "view_out")
        else:
            write_output(out, text, "SAMTOOLS", "view_out")
    elif sub == "sort":
        opts, pos = parse_generic(rest, value_opts=("-o", "-T", "-m", "--threads", "@"),
                                  flags=())
        raw = sys.stdin.buffer.read()
        out = (opts.get("o") or ["/dev/stdout"])[-1]
        text = (
            "STUB:samtools:sort\tthreads=%s\tmem=%s\n"
            % ((opts.get("threads") or opts.get("@") or [""])[-1],
               (opts.get("m") or [""])[-1])
        )
        if raw:
            text += raw.decode("utf-8", "replace")
        if out == "/dev/stdout":
            maybe_stdout(text, "SAMTOOLS", "sort_out")
        else:
            write_output(out, text, "SAMTOOLS", "sort_out")
    elif sub == "collate":
        opts, pos = parse_generic(rest, value_opts=("-@", "-n", "-l", "-T", "--threads"),
                                  flags=("O", "u", "f"))
        if not pos:
            die("collate requires input BAM")
        inp = pos[0]
        read_input_bytes(inp)
        text = "STUB:samtools:collate\tinput=%s\tprefix=%s\n" % (
            os.path.basename(inp), pos[1] if len(pos) > 1 else "")
        maybe_stdout(text, "SAMTOOLS", "collate")
    elif sub == "fastq":
        opts, pos = parse_generic(rest, value_opts=("-@", "-0", "-1", "-2", "-s"),
                                  flags=())
        raw = sys.stdin.buffer.read().decode("utf-8", "replace")
        mapping = (
            ("0", "fastq_other", "other"),
            ("1", "fastq_1", "r1"),
            ("2", "fastq_2", "r2"),
            ("s", "fastq_singleton", "singleton"),
        )
        for flag, key, label in mapping:
            vals = opts.get(flag)
            if not vals:
                continue
            path = vals[-1]
            text = (
                "STUB:samtools:fastq\toutput=%s\tstream=%s\n%s"
                % (label, raw.strip()[:200], "")
            )
            # deterministic FASTQ-like payload for this output class
            text += "@%s_READ\nACGT\n+\nIIII\n" % label
            write_output(path, text, "SAMTOOLS", key)
    elif sub == "stats":
        opts, pos = parse_generic(rest, value_opts=("--threads", "--reference", "@"),
                                  flags=())
        if not pos:
            die("stats requires input alignment")
        inp = pos[-1]
        read_input_bytes(inp)
        text = (
            "STUB:samtools:stats\tinput=%s\tthreads=%s\tref=%s\n"
            "SN\traw total sequences:\t4\n"
            "SN\treads mapped:\t4\n"
            % (os.path.basename(inp),
               (opts.get("threads") or [""])[-1],
               os.path.basename((opts.get("reference") or [""])[-1]))
        )
        maybe_stdout(text, "SAMTOOLS", "stats")
    elif sub == "index":
        opts, pos = parse_generic(rest, value_opts=(), flags=())
        if not pos:
            die("index requires input alignment")
        inp = pos[-1]
        read_input_bytes(inp)
        idx = inp + (".crai" if inp.endswith(".cram") else ".bai")
        write_output(idx, "STUB:samtools:index\tinput=%s\n" % os.path.basename(inp),
                     "SAMTOOLS", "index")
    else:
        die("samtools stub: unsupported subcommand %s" % sub)


def bwa(args, tool):
    log_call(tool, args)
    check_exit(tool)
    if not args or args[0] != "mem":
        die("%s stub: only mem supported" % tool)
    rest = args[1:]
    opts, pos = parse_generic(rest, value_opts=("-K", "-R", "-t", "-o", "-T"),
                              flags=("Y", "p", "C"))
    if len(pos) < 2:
        die("%s mem requires INDEX R1 [R2]; got %r" % (tool, pos))
    if len(pos) == 2:
        idx, r1, r2 = pos[0], pos[1], ""
    else:
        idx, r1, r2 = pos[-3], pos[-2], pos[-1]
    read_input_bytes(r1)
    if r2 and r2 != r1:
        read_input_bytes(r2)
    sam = (
        "STUB:%s:mem\n"
        "@HD\tVN:1.6\tSO:unsorted\n"
        "@SQ\tSN:chr1\tLN:8\n"
        "@CO\tBWA_SAM=1\n"
        "@CO\tINDEX=%s\n"
        "@CO\tREAD1=%s\n"
        "@CO\tREAD2=%s\n"
        "@CO\tARG_R=%s\n"
        "@CO\tARG_K=%s\n"
        "@CO\tARG_t=%s\n"
        "read1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n"
        % (tool, idx, os.path.basename(r1), os.path.basename(r2),
           (opts.get("R") or [""])[-1], (opts.get("K") or [""])[-1],
           (opts.get("t") or [""])[-1])
    )
    maybe_stdout(sam, tool.upper().replace("-", ""), "sam")


def fgbio(args):
    log_call("fgbio", args)
    check_exit("fgbio")
    subs = ("FastqToBam", "GroupReadsByUmi", "CallMolecularConsensusReads")
    sub = None
    sub_idx = None
    for i, a in enumerate(args):
        if a in subs:
            sub = a
            sub_idx = i
            break
    if sub is None:
        die("fgbio stub: unknown subcommand in %r" % (args,))
    rest = args[sub_idx + 1:]
    opts, pos = parse_generic(rest, value_opts=(
        "--input", "--output", "-i", "-o", "-f", "--grouping-metrics", "-s",
        "--read-structures", "--sample", "--library", "--min-reads",
        "--min-input-base-quality", "--threads", "-S"), flags=("async-io",))
    if sub == "FastqToBam":
        out = (opts.get("output") or [None])[-1]
        if not out:
            die("FastqToBam requires --output")
        # Collect all values following --input until the next option.
        inputs = []
        i = rest.index("--input") + 1 if "--input" in rest else -1
        while i > 0 and i < len(rest) and not rest[i].startswith("--"):
            inputs.append(rest[i])
            i += 1
        if len(inputs) < 2:
            die("FastqToBam requires two --input FASTQs")
        for path in inputs:
            read_input_bytes(path)
        rs = (opts.get("read-structures") or [None])[-1]
        sample = (opts.get("sample") or [None])[-1]
        lib = (opts.get("library") or [None])[-1]
        text = (
            "STUB:fgbio:FastqToBam\tinput1=%s\tinput2=%s\tread_structures=%s\t"
            "sample=%s\tlibrary=%s\n"
            % (os.path.basename(inputs[0]), os.path.basename(inputs[1]),
               rs, sample, lib)
        )
        write_output(out, text, "FGBIO", "bam")
    elif sub == "GroupReadsByUmi":
        inp = (opts.get("i") or [None])[-1]
        out = (opts.get("o") or [None])[-1]
        hist = (opts.get("f") or [None])[-1]
        metrics = (opts.get("grouping-metrics") or [None])[-1]
        strategy = (opts.get("s") or [None])[-1]
        if not all([inp, out, hist, metrics]):
            die("GroupReadsByUmi missing required -i/-o/-f/--grouping-metrics")
        read_input_bytes(inp)
        write_output(out,
                     "STUB:fgbio:GroupReadsByUmi\tinput=%s\tstrategy=%s\n"
                     % (os.path.basename(inp), strategy), "FGBIO", "bam")
        write_output(hist,
                     "STUB:fgbio:GroupReadsByUmi:histogram\tstrategy=%s\n"
                     "UMI_COUNT\t5\n" % strategy, "FGBIO", "hist")
        write_output(metrics,
                     "STUB:fgbio:GroupReadsByUmi:metrics\tinput=%s\tstrategy=%s\n"
                     % (os.path.basename(inp), strategy), "FGBIO", "metrics")
    elif sub == "CallMolecularConsensusReads":
        inp = (opts.get("input") or [None])[-1]
        out = (opts.get("output") or [None])[-1]
        if not inp or not out:
            die("CallMolecularConsensusReads requires --input/--output")
        read_input_bytes(inp)
        text = (
            "STUB:fgbio:CallMolecularConsensusReads\tinput=%s\tmin_reads=%s\t"
            "min_quality=%s\tthreads=%s\tstrand=%s\n"
            % (os.path.basename(inp), (opts.get("min-reads") or [""])[-1],
               (opts.get("min-input-base-quality") or [""])[-1],
               (opts.get("threads") or [""])[-1], (opts.get("S") or [""])[-1])
        )
        write_output(out, text, "FGBIO", "bam")


def snpeff(args):
    log_call("snpEff", args)
    check_exit("snpEff")
    csv_prefix = None
    pos = []
    i = 0
    while i < len(args):
        a = args[i]
        if a == "-csvStats":
            if i + 1 >= len(args):
                die("snpEff -csvStats requires a prefix")
            csv_prefix = args[i + 1]
            i += 2
            continue
        if a.startswith("-Xmx") or a.startswith("-XX:"):
            i += 1
            continue
        if a.startswith("-"):
            i += 1
            continue
        pos.append(a)
        i += 1
    if len(pos) < 2:
        die("snpEff requires DB and input VCF; got %r" % (pos,))
    db, inp = pos[-2], pos[-1]
    if not db:
        die("snpEff DB is empty")
    lines = read_input_text(inp).splitlines()
    out_lines = []
    data_count = 0
    for line in lines:
        if line.startswith("#"):
            out_lines.append(line)
            if line.startswith("##fileformat"):
                out_lines.append("##snpEff_version=STUB\tDB=%s" % db)
                out_lines.append("##STUB:snpeff=provenance")
        else:
            data_count += 1
            cols = line.split("\t")
            if len(cols) >= 8:
                cols[7] = cols[7] + ";SNPEFF_ANN=%s|STUB" % db
            else:
                cols.append("SNPEFF_ANN=%s|STUB" % db)
            out_lines.append("\t".join(cols))
    if csv_prefix:
        # snpEff 5.4c uses the -csvStats path verbatim (no suffix appended) and
        # derives <base>.genes.txt next to it; the default HTML summary is
        # written to snpEff_summary.html in the current working directory.
        csv = (
            "STUB:snpEff:csv\tdb=%s\tinput=%s\tvariants=%d\n"
            "SUMMARY\tvariants=%d\n" % (db, os.path.basename(inp), data_count, data_count)
        )
        write_output(csv_prefix, csv, "SNPEFF", "csv")
        csv_base = os.path.basename(csv_prefix)
        if csv_base.endswith(".csv"):
            csv_base = csv_base[:-len(".csv")]
        genes_path = os.path.join(os.path.dirname(csv_prefix),
                                  csv_base + ".genes.txt")
        write_output(genes_path,
                     "STUB:snpEff:genes\tdb=%s\tvariants=%d\n"
                     % (db, data_count), "SNPEFF", "genes")
    write_output("snpEff_summary.html",
                 "<html><body>STUB:snpEff:html\tdb=%s\tvariants=%d</body></html>\n"
                 % (db, data_count), "SNPEFF", "html")
    vcf = "\n".join(out_lines) + "\n"
    maybe_stdout(vcf, "SNPEFF", "vcf")


def bgzip(args):
    log_call("bgzip", args)
    check_exit("bgzip")
    use_stdout = "-c" in args or "--stdout" in args
    files = [a for a in args if not a.startswith("-")]
    if files:
        raw = read_input_bytes(files[-1])
    else:
        raw = sys.stdin.buffer.read()
    if action_for("BGZIP", "output") == "omit":
        return
    if action_for("BGZIP", "output") == "empty":
        data = b""
    else:
        # deterministic gzip container (mtime=0)
        buf = io.BytesIO()
        with gzip.GzipFile(fileobj=buf, mode="wb", mtime=0) as gz:
            gz.write(raw)
        data = buf.getvalue()
    if use_stdout or not files:
        sys.stdout.buffer.write(data)
        sys.stdout.buffer.flush()
    else:
        write_text(files[-1] + ".gz", data, binary=True)


def tabix(args):
    log_call("tabix", args)
    check_exit("tabix")
    pos = [a for a in args if not a.startswith("-")]
    if not pos:
        die("tabix requires an input file")
    inp = pos[-1]
    read_input_bytes(inp)
    write_output(inp + ".tbi",
                 "STUB:tabix\tinput=%s\n" % os.path.basename(inp),
                 "TABIX", "tbi")


def bcftools(args):
    log_call("bcftools", args)
    check_exit("bcftools")
    if not args or args[0] != "stats":
        die("bcftools stub: only stats supported: %r" % (args,))
    pos = [a for a in args[1:] if not a.startswith("-")]
    if not pos:
        die("bcftools stats requires input VCF")
    inp = pos[-1]
    text = read_input_text(inp)
    n = len([l for l in text.splitlines() if l and not l.startswith("#")])
    out = (
        "STUB:bcftools:stats\tinput=%s\n"
        "SN\t0\tnumber of samples:\t1\n"
        "SN\t0\tnumber of records:\t%d\n"
        "TSTV\t0\t12\t4\t3.0\n" % (os.path.basename(inp), n)
    )
    maybe_stdout(out, "BCFTOOLS", "stats")


def vcftools(args):
    log_call("vcftools", args)
    check_exit("vcftools")
    inp = None
    out_prefix = None
    flag = None
    i = 0
    while i < len(args):
        a = args[i]
        if a in ("--gzvcf", "--vcf"):
            inp = args[i + 1]
            i += 2
        elif a == "--out":
            out_prefix = args[i + 1]
            i += 2
        elif a == "--TsTv-by-count":
            flag = "count"
            i += 1
        elif a == "--TsTv-by-qual":
            flag = "qual"
            i += 1
        elif a == "--FILTER-summary":
            flag = "filter"
            i += 1
        else:
            i += 1
    if not inp or not out_prefix or not flag:
        die("vcftools stub: missing input/out/flag in %r" % (args,))
    text = read_input_text(inp)
    n = len([l for l in text.splitlines() if l and not l.startswith("#")])
    if flag == "count":
        suffix = ".TsTv.count"
        body = (
            "STUB:vcftools:TsTv-by-count\tinput=%s\tN_ALT_ALLELES\tN_TRANSITIONS\tN_TRANSVERSIONS\n"
            "N_ALT_ALLELES\tN_TRANSITIONS\tN_TRANSVERSIONS\n"
            "2\t12\t4\n" % os.path.basename(inp)
        )
    elif flag == "qual":
        suffix = ".TsTv.qual"
        body = (
            "STUB:vcftools:TsTv-by-qual\tinput=%s\n"
            "QUAL\tN_ALT_ALLELES\tN_TRANSITIONS\tN_TRANSVERSIONS\n"
            "50\t2\t12\t4\n" % os.path.basename(inp)
        )
    else:
        suffix = ".FILTER.summary"
        body = (
            "STUB:vcftools:FILTER-summary\tinput=%s\n"
            "FILTER\tN_VARIANTS\tN_Ts\tN_Tv\n"
            "PASS\t%d\t12\t4\n" % (os.path.basename(inp), n)
        )
    write_output(out_prefix + suffix, body, "VCFTOOLS", "out")


def mosdepth(args):
    log_call("mosdepth", args)
    check_exit("mosdepth")
    opts, pos = parse_generic(args, value_opts=("--threads", "--fasta", "--by", "-t", "-b", "-f", "-n"),
                              flags=("fast-mode", "n", "fast-mode"))
    # parse_generic treats -n as option; remove leading option values from pos
    # by manually collecting final two positional tokens.
    p = []
    skip = False
    for a in args:
        if skip:
            skip = False
            continue
        if a in ("--threads", "--fasta", "--by", "-t", "-b", "-f"):
            skip = True
            continue
        if a.startswith("-"):
            continue
        p.append(a)
    if len(p) < 2:
        die("mosdepth stub: expected PREFIX INPUT, got %r" % (p,))
    prefix, inp = p[-2], p[-1]
    read_input_bytes(inp)
    base = "STUB:mosdepth\tinput=%s\tprefix=%s\targs=%s\n" % (
        os.path.basename(inp), os.path.basename(prefix), " ".join(args))
    write_output(prefix + ".mosdepth.global.dist.txt",
                 base + "STUB:mosdepth:global\t0\t0.50\t8\n", "MOSDEPTH", "global")
    write_output(prefix + ".mosdepth.summary.txt",
                 base + "STUB:mosdepth:summary\tmean=10.0\tmin=1\tmax=20\n",
                 "MOSDEPTH", "summary")
    write_output(prefix + ".regions.bed.gz",
                 base + "STUB:mosdepth:regions\tchr1\t1\t8\t10.0\n",
                 "MOSDEPTH", "regions")
    write_output(prefix + ".regions.bed.gz.csi",
                 base + "STUB:mosdepth:csi\n", "MOSDEPTH", "csi")


def main():
    if len(sys.argv) >= 2 and os.path.basename(sys.argv[0]).startswith("branch_coverage_phase1_stub"):
        tool = sys.argv[1]
        args = sys.argv[2:]
    else:
        tool = os.path.basename(sys.argv[0])
        args = sys.argv[1:]
    if tool in ("bwa", "bwa-mem2"):
        bwa(args, tool)
    elif tool == "samtools":
        samtools(args)
    elif tool == "gatk":
        gatk(args)
    elif tool == "fgbio":
        fgbio(args)
    elif tool == "snpEff":
        snpeff(args)
    elif tool == "bgzip":
        bgzip(args)
    elif tool == "tabix":
        tabix(args)
    elif tool == "bcftools":
        bcftools(args)
    elif tool == "vcftools":
        vcftools(args)
    elif tool == "mosdepth":
        mosdepth(args)
    else:
        die("unknown stub tool: " + tool)


if __name__ == "__main__":
    main()
