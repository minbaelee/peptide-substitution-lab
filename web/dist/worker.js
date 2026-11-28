/* 사용자 입력은 메시지 데이터로만 전달한다. Python 코드로 조립하지 않는다. */
'use strict';
let engine;
let summaryInput, distance;
async function boot(affinity) {
  const base = new URL('./runtime/', self.location.href).href;
  importScripts(base + 'pyodide.js');
  const py = await loadPyodide({indexURL: base});
  await py.loadPackage('biopython');
  const sources = affinity ? ['peptide_tools.py', 'affinity_analysis.py'] :
    ['peptide_tools.py', 'run_analysis.py', 'plot_results.py', 'web_bridge.py'];
  await Promise.all(sources.map(async name => {
    const response = await fetch('./' + name);
    if (!response.ok) throw new Error('Source load failed: ' + name);
    py.FS.writeFile(name, await response.text(), {encoding: 'utf8'});
  }));
  py.runPython(affinity ? 'import json\nfrom affinity_analysis import analyze_affinities, distance_summary' :
    'from web_bridge import run_lab, export_plot');
  return py;
}
self.onmessage = async ({data}) => {
  try {
    engine ??= boot(data.action === 'affinity').catch(error => {
      engine = undefined;
      throw error;
    });
    const py = await engine;
    if (data.action === 'affinity') {
      py.globals.set('csv_text', data.csv);
      py.globals.set('reference_id', data.reference || '');
      const json = py.runPython('analysis = analyze_affinities(csv_text, reference_id or None)\njson.dumps(analysis, allow_nan=False)');
      if (summaryInput !== data.csv) {
        distance = JSON.parse(py.runPython('json.dumps(distance_summary(analysis["rows"]), allow_nan=False)'));
        summaryInput = data.csv;
      }
      self.postMessage({type: 'affinity', ticket: data.ticket, result: JSON.parse(json), distance});
    } else if (data.action === 'run') {
      py.globals.set('fasta_input', data.fasta);
      const result = JSON.parse(py.runPython('run_lab(fasta_input, multiple=True)'));
      self.postMessage({type: 'results', ...result});
    } else if (data.action === 'png') {
      await py.loadPackage('matplotlib');
      py.runPython('export_plot()');
      const png = py.FS.readFile('peptide_comparison.png');
      self.postMessage({type: 'png', png}, [png.buffer]);
    }
  } catch (error) {
    self.postMessage({type: 'failure', ticket: data.ticket, reason: String(error.message || error)});
  }
};
