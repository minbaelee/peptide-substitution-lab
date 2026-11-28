"""브라우저 입력을 원래 과제의 FASTA → CSV 분석에 연결한다."""
import csv
import io
import json
from pathlib import Path
from Bio.SeqUtils.ProtParamData import kd
from run_analysis import compare_input_reference, write_summary


def run_lab(fasta, *, multiple=False):
    Path('input.fasta').write_text(fasta, encoding='utf-8')
    rows, reference_no, changes = compare_input_reference('input.fasta', multiple=multiple)
    write_summary(rows, 'summary.csv')
    with open('summary.csv', encoding='utf-8', newline='') as file:
        csv_text = file.read()
    # 그래프와 표는 화면에 제공하는 CSV를 다시 읽은 값으로 만든다.
    return json.dumps({
        'csv': csv_text, 'rows': list(csv.DictReader(io.StringIO(csv_text))),
        'reference_no': str(reference_no), 'changes': changes, 'hydropathy': kd,
    })


def export_plot():
    from plot_results import make_plot
    make_plot('summary.csv', 'peptide_comparison.png')
