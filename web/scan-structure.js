'use strict';

const combination = new Map();
let viewer, previewModel, previewSelection, viewerHome;
const backboneNames = ['N','CA','C','O','OXT'];

function candidateSequence(sites, declared, substitutions) {
  const contexts = substitutions.map(({site}) => seqForSite(sites,site,declared));
  const first = contexts[0];
  if (!first || contexts.some(context => context.scope !== first.scope || context.seq !== first.seq)) return null;
  const letters = [...first.seq];
  const changed = new Set();
  contexts.forEach(({index},i) => {
    letters[index] = substitutions[i].aa;
    changed.add(index);
  });
  return {letters,changed,scope:first.scope};
}

function closePreview() {
  previewModel = null;
  el('previewSection').hidden = true;
  el('viewerStatus').textContent = '';
  el('saveModelPdb').disabled = true;
  el('saveView').disabled = true;
  el('focusCombo').disabled = true;
  el('resetView').disabled = true;
}

function clearCombination() {
  combination.clear();
  closePreview();
  renderCombination();
}

function renderCombination() {
  const entries = [...combination.values()];
  const list = el('comboList');
  list.replaceChildren();
  for (const {site,aa} of entries) {
    const button = document.createElement('button');
    button.type = 'button';
    const label = siteLabel(site) + '→' + aa;
    button.textContent = label + ' ×';
    button.setAttribute('aria-label',label + ' 제거');
    button.onclick = () => {
      combination.delete(site.num);
      updateCombination();
    };
    const li = document.createElement('li');
    li.append(button);
    list.append(li);
  }
  el('comboSeq').replaceChildren();
  el('saveCombo').disabled = true;
  el('emptyCombo').disabled = !entries.length;
  if (!entries.length) {
    el('comboSummary').textContent = '담은 치환이 없습니다. 3D에서 기준 구조를 열 수 있습니다.';
    return;
  }
  const partner = el('partner').value;
  const context = candidateSequence([...complex.get(partner).values()],complex.declared.get(partner),entries);
  const total = entries.reduce((sum,row) => sum + row.score,0) / 100;
  el('comboSummary').textContent = entries.length + '개 치환 · 개별 점수 합 ' + signedNumber(total) +
    (context ? ' · ' + context.scope : ' · 좌표가 끊긴 구간이라 하나의 후보 FASTA를 만들 수 없습니다.');
  if (!context) return;
  const fragment = document.createDocumentFragment();
  context.letters.forEach((aa,i) => {
    if (context.changed.has(i)) {
      const mark = document.createElement('mark');
      mark.textContent = aa;
      fragment.append(mark);
    } else fragment.append(aa);
  });
  el('comboSeq').append(fragment);
  el('saveCombo').disabled = false;
}

function updateCombination() {
  renderCombination();
  if (!el('previewSection').hidden) showPreview();
}

function rankedCandidates(rows,limit) {
  const topAtEachSite = rows.flatMap(row => {
    const best = substitutionScan(row)[0];
    return best.scores[nominal] > 0 ? [{site:row.site,aa:best.aa,score:best.scores[nominal]}] : [];
  });
  topAtEachSite.sort((a,b) => b.score - a.score);
  return topAtEachSite.slice(0,limit);
}

function putSelectedVariant() {
  const selected = variants.find(row => row.aa === el('designAA').value);
  if (!selected || selected.scores[nominal] === null) return;
  const site = chosenSite.site;
  combination.set(site.num,{site,aa:selected.aa,score:selected.scores[nominal]});
  updateCombination();
}

function putTopCandidates() {
  const input = el('comboLimit');
  if (!input.reportValidity()) return;
  const limit = Number(input.value);
  if (!Number.isInteger(limit) || limit < 1 || limit > 20) return;
  combination.clear();
  for (const entry of rankedCandidates(designRows,limit)) combination.set(entry.site.num,entry);
  updateCombination();
  if (!combination.size) el('comboSummary').textContent = '이 범위에서 양수인 접촉 선호도 변화를 찾지 못했습니다.';
}

function downloadLink(url, name) {
  const a = document.createElement('a');
  a.href = url;
  a.download = name;
  a.click();
}

function saveCombination() {
  const labels = [...combination.values()].map(({site,aa}) => siteLabel(site) + aa);
  const sequence = el('comboSeq').textContent;
  if (!sequence) return;
  const fasta = '>candidate_' + labels.join('_') + '\n' + sequence.match(/.{1,70}/g).join('\n') + '\n';
  const url = URL.createObjectURL(new Blob([fasta],{type:'text/plain'}));
  downloadLink(url,'candidate.fasta');
  setTimeout(() => URL.revokeObjectURL(url),1000);
}

const subtract = (a,b) => a.map((value,i) => value - b[i]);
const cross = (a,b) => [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
function normalized(vector) {
  const length = Math.hypot(...vector);
  return length > 1e-8 ? vector.map(value => value / length) : null;
}
function fromBackbone(atoms) {
  const {N,CA,C} = atoms;
  if (!N || !CA || !C) return null;
  const x = normalized(subtract(N,CA));
  const z = x && normalized(cross(x,subtract(C,CA)));
  if (!z) return null;
  const y = cross(z,x);
  return ([dx,dy,dz]) => CA.map((value,i) => value + dx*x[i] + dy*y[i] + dz*z[i]);
}

function coordinateModel(pdb,target,partner,substitutions) {
  const changed = new Map(substitutions.map(({site,aa}) => [site.num,{aa,lines:[]}]));
  const headers = [], records = [], alreadyRead = new Set();
  for (const line of pdb.split(/\r?\n/)) {
    if (line.startsWith('ENDMDL')) break;
    if (/^(HELIX |SHEET )/.test(line)) headers.push(line);
    if (!line.startsWith('ATOM  ') || ![' ','A','1'].includes(line[16])) continue;
    const chain = line[21], position = line.slice(22,27).trim(), atom = line.slice(12,16).trim();
    if (chain !== target && chain !== partner) continue;
    const key = chain + ':' + position + ':' + atom;
    if (alreadyRead.has(key)) continue;
    alreadyRead.add(key);
    const entry = chain === partner ? changed.get(position) : null;
    const clean = line.slice(0,16) + ' ' + line.slice(17);
    if (entry) {
      if (!entry.lines.length) records.push(entry);
      entry.lines.push(clean);
    } else records.push(clean);
  }
  let serial = 0;
  const skipped = [];
  const output = [...headers];
  const addAtom = line => output.push(line.slice(0,6) + String(++serial).padStart(5) + line.slice(11));
  for (const record of records) {
    if (typeof record === 'string') {
      addAtom(record);
      continue;
    }
    const backbone = record.lines.filter(line => backboneNames.includes(line.slice(12,16).trim()));
    const coords = Object.fromEntries(backbone.map(line => [line.slice(12,16).trim(),
      [30,38,46].map(i => Number(line.slice(i,i+8)))]));
    const toWorld = fromBackbone(coords);
    if (!toWorld) {
      skipped.push(record.lines[0].slice(22,27).trim());
      backbone.forEach(addAtom);
      continue;
    }
    const [name,atoms] = sidechains[record.aa];
    for (const line of backbone) addAtom(line.slice(0,17) + name + line.slice(20));
    const origin = backbone[0];
    for (const [atom,local] of Object.entries(atoms)) {
      const xyz = toWorld(local).map(value => value.toFixed(3).padStart(8)).join('');
      const atomField = (' ' + atom).padEnd(4,' ');
      addAtom('ATOM       ' + ' ' + atomField + ' ' + name + origin.slice(20,30) +
        xyz + '  1.00  0.00           ' + atom[0]);
    }
  }
  if (serial > 99999) throw Error('PDB 형식으로 표시할 수 있는 원자 수를 넘었습니다.');
  const remarks = substitutions.length ? [
    'REMARK 900 TEMPLATE-BASED MUTATION MODEL FROM PEPTIDE SUBSTITUTION LAB',
    'REMARK 900 INPUT BACKBONE FIXED; STANDARD SIDE CHAIN COORDINATES PLACED.',
    'REMARK 900 NO ENERGY MINIMIZATION OR EXPERIMENTAL STRUCTURE VALIDATION.',
    ...skipped.map(position => 'REMARK 900 SIDE CHAIN NOT MODELED AT CHAIN ' + partner + ' RESIDUE ' + position)
  ] : ['REMARK 900 REFERENCE COORDINATES FROM TWO SELECTED INPUT PDB CHAINS.'];
  return {pdb:[...remarks,...output,'END'].join('\n') + '\n',skipped};
}

function renderModel(destination,pdb,changed) {
  destination.removeAllModels();
  const model = destination.addModel(pdb,'pdb');
  const target = el('target').value, partner = el('partner').value;
  const direct = new Set(changed.map(entry => entry.site.num));
  const emphasized = model.selectedAtoms({chain:partner.trim() || ' '}).filter(atom =>
    direct.has(String(atom.resi)+(atom.icode || '').trim())).map(atom => atom.index);
  model.setStyle({chain:target.trim() || ' '},{cartoon:{color:'#63869c'}});
  model.setStyle({chain:partner.trim() || ' '},{cartoon:{color:'#147f79'},stick:{radius:.11,color:'#147f79'}});
  if (emphasized.length) destination.addStyle({index:emphasized},{stick:{radius:.23,color:'#dc7823'},sphere:{scale:.27,color:'#dc7823'}});
  return emphasized;
}

function showPreview() {
  el('previewSection').hidden = false;
  previewModel = null;
  el('saveModelPdb').disabled = true;
  try {
    const substitutions = [...combination.values()];
    const model = coordinateModel(sourcePdb,el('target').value,el('partner').value,substitutions);
    previewModel = model.pdb;
    el('saveModelPdb').disabled = false;
    const lib = window.$3Dmol;
    if (!lib) throw Error('동봉한 3Dmol.js 파일을 찾을 수 없습니다. ZIP을 모두 풀고 다시 여세요.');
    if (!viewer) viewer = lib.createViewer(el('comboViewer'),{backgroundColor:'#f3f7fa',antialias:true});
    if (!viewer) throw Error('이 브라우저에서 WebGL 3D를 열 수 없습니다.');
    previewSelection = renderModel(viewer,model.pdb,substitutions);
    viewer.resize();
    viewer.zoomTo();
    viewer.render();
    viewerHome = viewer.getView();
    el('saveView').disabled = false;
    el('focusCombo').disabled = !previewSelection.length;
    el('resetView').disabled = false;
    el('viewerStatus').textContent = substitutions.length
      ? '파랑 · 고정 체인 / 청록 · 치환 체인 / 주황 · 선택한 위치. 주사슬 고정, 표준 곁사슬 자세를 사용한 근사 모형.' +
        (model.skipped.length ? ' 곁사슬 배치 불가 ' + model.skipped.join(', ') + ' (주사슬 좌표 부족).' : '')
      : '입력 PDB의 기준 복합체. 파랑은 고정 체인, 청록은 치환 체인입니다.';
  } catch (error) {
    el('saveView').disabled = true;
    el('focusCombo').disabled = true;
    el('resetView').disabled = true;
    el('viewerStatus').textContent = error.message + (previewModel ? ' 생성한 좌표는 PDB로 저장할 수 있습니다.' : '');
  }
}

function saveStructurePdb() {
  if (!previewModel) return;
  const name = combination.size ? 'candidate-structure.pdb' : 'reference-structure.pdb';
  const url = URL.createObjectURL(new Blob([previewModel],{type:'chemical/x-pdb'}));
  downloadLink(url,name);
  setTimeout(() => URL.revokeObjectURL(url),1000);
}

function saveStructureImage() {
  const container = document.createElement('div');
  Object.assign(container.style,{position:'fixed',left:'-10000px',width:'1920px',height:'1080px'});
  document.body.append(container);
  let hd;
  try {
    hd = window.$3Dmol.createViewer(container,{backgroundColor:'#f3f7fa',antialias:true});
    renderModel(hd,previewModel,[...combination.values()]);
    hd.setView(viewer.getView());
    hd.render();
    downloadLink(hd.pngURI(),'candidate-structure.png');
  } catch (error) {
    el('viewerStatus').textContent = 'PNG 저장을 완료하지 못했습니다. ' + error.message;
  } finally {
    hd?.clear();
    container.remove();
  }
}

el('addVariant').onclick = putSelectedVariant;
el('autoCombo').onclick = putTopCandidates;
el('emptyCombo').onclick = () => { combination.clear(); updateCombination(); };
el('saveCombo').onclick = saveCombination;
el('showPreview').onclick = showPreview;
el('resetView').onclick = () => { viewer.setView(viewerHome); viewer.render(); };
el('focusCombo').onclick = () => { viewer.zoomTo({index:previewSelection}); viewer.render(); };
el('saveModelPdb').onclick = saveStructurePdb;
el('saveView').onclick = saveStructureImage;
new ResizeObserver(() => {
  if (viewer && !el('previewSection').hidden) { viewer.resize(); viewer.render(); }
}).observe(el('comboViewer'));
