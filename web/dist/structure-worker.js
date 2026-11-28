'use strict';
let engine;
async function loadEngine() {
  const root = new URL('./runtime/', self.location.href).href;
  importScripts(root + 'pyodide.js');
  const py = await loadPyodide({indexURL:root});
  await py.loadPackage('biopython');
  const response = await fetch('./sequence_model.py');
  if (!response.ok) throw new Error('서열 모형 계산 파일을 열 수 없습니다.');
  py.FS.writeFile('sequence_model.py', await response.text(), {encoding:'utf8'});
  py.runPython('from sequence_model import sequence_model');
  return py;
}
self.onmessage = async ({data}) => {
  try {
    engine ??= loadEngine().catch(err => {engine=undefined; throw err;});
    const py = await engine;
    py.globals.set('sequence_text', data.sequence);
    py.globals.set('backbone_type', data.backbone);
    const pdb = py.runPython('sequence_model(sequence_text, backbone_type)');
    self.postMessage({ticket:data.ticket, pdb});
  } catch (err) {
    self.postMessage({ticket:data.ticket, error:String(err.message || err)});
  }
};
