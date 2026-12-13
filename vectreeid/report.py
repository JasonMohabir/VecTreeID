"""Generate an offline report with escaped table cells and no external assets."""

from collections import Counter
from html import escape
from pathlib import Path
from string import Template

from . import __version__
from .results import LABELS


def _cell(value):
    return escape(str(value)) if value != "" and value is not None else "—"


def _row(row, fasta):
    code = row["status"]
    name = _cell(row["taxon_name"])
    missing = ' class="no-taxon"' if not row["taxon_name"] else ""
    if row["taxon_rank"] == "species":
        name = f"<i>{name}</i>"
    totals = "" if fasta else f'<td>{row["input_reads"]:,}</td><td>{row["retained_reads"]:,}</td>'
    return (f'<tr data-status="{code}"{missing}><th scope="row">{_cell(row["sample_id"])}</th>'
            f'<td>{LABELS[code]}</td>'
            f'<td>{name}</td><td>{_cell(row["taxon_rank"])}</td><td>{_cell(row["taxon_id"])}</td>'
            f'{totals}<td>{row["assigned_asvs"]} / {row["reported_asvs"]}</td></tr>')


def write_report(prefix, rows, args):
    template = Template(Path(__file__).with_name("report.html").read_text(encoding="utf-8"))
    totals = Counter(row["status"] for row in rows)
    assigned = totals["assigned"] + totals["partial"]
    n = len(rows)
    fasta = bool(args.input_fasta)
    options = "".join(f'<option value="{code}">{LABELS[code]} ({count})</option>'
                      for code, count in totals.most_common())
    method = "BLAST only" if args.blast_only else "BLAST and tree placement"
    kind = "FASTA records" if fasta else "DADA2 samples"
    if args.demo:
        kind = "Demonstration · Fictional samples"
    unit = "record" if fasta else "sample"
    summary = f"{assigned:,} of {n:,} {unit}{'' if n == 1 else 's'} assigned"
    if n:
        summary += f" ({assigned/n:.1%})"
    html = template.substitute(
        version=__version__, title="Sample assignments" if args.demo else escape(args.name), stem=escape(prefix.name),
        marker=escape(args.amplicon), method=method, kind=kind,
        summary=summary, identifier="Record ID" if fasta else "Sample ID",
        note=("ASVs are shown as assigned / reported." if fasta else
              "ASVs are shown as assigned / reported. The taxon is for the most abundant reported variant."),
        options=options, rows="".join(_row(row, fasta) for row in rows),
        reads="" if fasta else "<th>Input reads</th><th>Retained</th>",
        no_data="" if n else "<p class='blank'>The input table contained no sample rows.</p>",
    )
    Path(f"{prefix}.report.html").write_text(html, encoding="utf-8")
