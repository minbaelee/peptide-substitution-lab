'use strict';
const $ = id => document.getElementById(id);
const example = $('fasta').defaultValue;
const aminoAcids = {
  A: '알라닌', C: '시스테인', D: '아스파트산', E: '글루탐산', F: '페닐알라닌',
  G: '글리신', H: '히스티딘', I: '아이소류신', K: '라이신', L: '류신',
  M: '메티오닌', N: '아스파라긴', P: '프롤린', Q: '글루타민', R: '아르기닌',
  S: '세린', T: '트레오닌', V: '발린', W: '트립토판', Y: '티로신'
};
const errorLabels = {
  empty_sequence: '빈 서열', invalid_character: '표준 아미노산 기호를 확인하세요',
  duplicate_id: '중복 ID', empty_id: 'ID 없음', invalid_reference: '기준 서열 오류',
  length_mismatch: '기준과 길이가 다름', identical_to_reference: '기준과 동일한 서열',
  not_single_substitution: '기준과 두 자리 이상 다름'
};
const pageSize = 12;
let pageStart = 0, selected = null, metric = 'charge_pH7';
let result = null, busy = false, worker = null, timeout;
function node(tag, text, cls) {
  const el = document.createElement(tag);
  if (text !== undefined) el.textContent = text;
  if (cls) el.className = cls;
  return el;
}
function currentReference() {
  return result?.rows.find(row => row.record_no === result.reference_no && row.status === 'ok');
}
function changeName(change) { return change.old + change.position + change.new; }
function changeLabel(sites) {
  return sites.length <= 2 ? sites.map(changeName).join(' · ') : changeName(sites[0]) + ' 외 ' + (sites.length - 1) + '곳';
}
function sign(value) {return (value > 0 ? '+' : '') + value.toFixed(4).replace('-', '−');}
function status(text, isError = false) {
  $('status').textContent = text;
  $('status').classList.toggle('error', isError);
}
function pick(recordNo) {
  selected = recordNo;
  const change = result?.changes[recordNo];
  if (change) pageStart = Math.floor((change[0].position - 1) / pageSize) * pageSize;
  makeSequence();
  renderChart();
}
function makeSequence() {
  const base = currentReference();
  const residues = $('residues');
  residues.replaceChildren();
  $('base-length').textContent = base ? base.aa_length + ' aa' : '';
  $('base-id').textContent = base && base.sequence_id !== 'reference' ? base.sequence_id : '';
  $('sequence-pages').hidden = !base || base.sequence.length <= pageSize;
  const active = result?.changes[selected];
  $('site-choice').textContent = active ? changeLabel(active) : '';
  if (!base) {
    $('site-hint').textContent = result ? '입력창에서 기준 서열의 오류를 확인하세요.' : '분석을 실행하면 기준 서열이 표시됩니다.';
    return;
  }
  const changes = Object.entries(result.changes);
  $('site-hint').textContent = changes.length ? '강조된 위치나 그래프에서 치환을 선택하세요.' : '기준 서열만 표시하고 있습니다.';
  const end = Math.min(pageStart + pageSize, base.sequence.length);
  for (let i = pageStart; i < end; i++) {
    const atPosition = changes.filter(([, sites]) => sites.some(site => site.position === i + 1));
    const el = node(atPosition.length ? 'button' : 'span', undefined, 'residue');
    el.append(node('strong', base.sequence[i]), node('small', String(i + 1)));
    if (atPosition.length) {
      el.type = 'button';
      el.classList.add('pick');
      const isActive = active?.some(site => site.position === i + 1);
      el.classList.toggle('selected', isActive);
      el.setAttribute('aria-pressed', String(isActive));
      const names = atPosition.map(([, sites]) => changeLabel(sites)).join(', ');
      el.title = names;
      el.setAttribute('aria-label', (i + 1) + '번 ' + names + ' 치환 선택');
      el.onclick = () => pick(isActive ? selected : atPosition[0][0]);
    }
    residues.appendChild(el);
  }
  $('sequence-range').textContent = (pageStart + 1) + '–' + end + ' / ' + base.sequence.length;
  $('prev-page').disabled = pageStart === 0;
  $('next-page').disabled = end === base.sequence.length;
}
const turnSequences = ['SWTWEGNKWTWK', 'SWTWENGKWTWK'];
const turnFasta = '>trpzip1\n' + turnSequences[0] + '\n>trpzip2\n' + turnSequences[1] + '\n';
const chemistry = {
  K:'주로 양전하', R:'주로 양전하', D:'주로 음전하', E:'주로 음전하',
  H:'일부 양전하', S:'극성 하이드록실기', T:'극성 하이드록실기', Y:'방향족 고리와 하이드록실기',
  N:'극성 아마이드기', Q:'극성 아마이드기', L:'비극성 탄화수소 곁사슬', I:'비극성 탄화수소 곁사슬',
  V:'비극성 탄화수소 곁사슬', A:'작은 비극성 메틸기', G:'곁사슬이 수소 한 개', P:'주사슬 질소와 이어진 고리',
  C:'티올기', M:'황을 포함한 비극성 곁사슬', F:'비극성 방향족 고리', W:'인돌 고리'
};
function showAlignment(base, variant, sites) {
  const box = $('alignment');
  box.replaceChildren();
  const changedPositions = new Set(sites.map(site => site.position));
  const end = Math.min(pageStart + pageSize, base.length);
  const table = node('table');
  const thead = table.createTHead(), head = thead.insertRow();
  head.append(node('th','위치'));
  for (let i = pageStart; i < end; i++) head.append(node('th', String(i + 1)));
  const body = table.createTBody();
  for (const [label, sequence] of [['기준',base],['비교',variant]]) {
    const tr = body.insertRow();
    const th = node('th',label); th.scope = 'row'; tr.append(th);
    for (let i = pageStart; i < end; i++) tr.append(node('td', sequence[i], changedPositions.has(i+1) ? 'different' : ''));
  }
  box.append(table);
}
function renderFocus() {
  const base = currentReference();
  const changed = result?.rows.find(row => row.record_no === selected);
  const sites = result?.changes[selected];
  const choices = $('story-variant');
  choices.replaceChildren();
  for (const row of result?.rows || []) {
    const edits = result.changes[row.record_no];
    if (edits) choices.add(new Option(row.sequence_id + '　' + changeLabel(edits), row.record_no));
  }
  choices.disabled = !choices.length;
  choices.value = selected || '';
  const refLink = $('ref-model'), varLink = $('var-model');
  const pairLink = $('predict-pair');
  pairLink.hidden = ![base, changed].every(row => row && row.sequence.length >= 4 && row.sequence.length <= 40);
  if (!pairLink.hidden) pairLink.href = './predict.html#' + new URLSearchParams({ref:base.sequence,alt:changed.sequence});
  refLink.hidden = !base || base.aa_length > 200;
  varLink.hidden = refLink.hidden || !changed || !sites;
  if (!refLink.hidden) refLink.href = './structure.html#' + new URLSearchParams({seq:base.sequence});
  if (!varLink.hidden) varLink.href = './structure.html#' + new URLSearchParams({seq:changed.sequence, ref:base.sequence});
  const text = $('focus-text');
  text.replaceChildren(); $('alignment').replaceChildren(); $('fold-evidence').hidden = true;
  if (!base || !changed || !sites) {
    $('focus-title').textContent = '비교할 두 서열';
    text.textContent = base ? '기준과 길이가 같은 비교 서열을 하나 더 입력하세요.' : 'FASTA를 입력한 뒤 분석을 실행하면 바뀐 자리를 볼 수 있습니다.';
    return;
  }
  showAlignment(base.sequence, changed.sequence, sites);
  const sameComposition = [...base.sequence].sort().join('') === [...changed.sequence].sort().join('');
  const dq = Number(changed.charge_pH7) - Number(base.charge_pH7);
  const dg = Number(changed.gravy) - Number(base.gravy);
  const title = sites.length === 1 ? sites[0].position + '번 ' + aminoAcids[sites[0].old] + ' → ' + aminoAcids[sites[0].new]
    : sameComposition ? '아미노산의 종류와 개수는 같고 순서가 달라졌습니다' : sites.length + '곳의 아미노산이 바뀌었습니다';
  $('focus-title').textContent = title;
  const list = node('ul');
  for (const site of sites.slice(0,12)) {
    list.append(node('li', site.position + '번 · ' + aminoAcids[site.old] + '(' + site.old + ', ' + chemistry[site.old] + ') → '
      + aminoAcids[site.new] + '(' + site.new + ', ' + chemistry[site.new] + ')'));
  }
  if (sites.length > 12) list.append(node('li', '이 밖에 ' + (sites.length-12) + '개 위치가 다릅니다.'));
  text.append(list);
  const charge = Math.abs(dq) < 1e-9 ? 'pH 7에서 추정한 전체 순전하는 같습니다.' :
    'pH 7에서 펩타이드 전체의 추정 순전하는 ' + (dq < 0 ? '음의 방향' : '양의 방향') + '으로 이동합니다.';
  const hydropathy = sameComposition ? '같은 잔기 점수들을 평균하므로 전체 평균 소수성도 같습니다.' :
    Math.abs(dg) < 1e-9 ? '전체 평균 소수성은 같습니다.' :
    'Kyte–Doolittle 척도에서 전체 평균 소수성은 ' + (dg > 0 ? '높아집니다.' : '낮아집니다.');
  text.append(node('p',charge + ' ' + hydropathy));
  const knownPair = turnSequences.includes(base.sequence) && turnSequences.includes(changed.sequence);
  $('fold-evidence').hidden = !knownPair;
  if (knownPair) { refLink.hidden = true; varLink.hidden = true; }
}
function renderChart() {
  const valid = (result?.rows || []).filter(r => r.status === 'ok');
  const isCharge = metric === 'charge_pH7';
  $('chart-description').textContent = isCharge ? 'pH 7에서 펩타이드가 띠는 추정 순전하 (e)' : 'Kyte–Doolittle 척도의 평균 소수성 점수';
  $('charge').setAttribute('aria-pressed', String(isCharge)); $('gravy').setAttribute('aria-pressed', String(!isCharge));
  const chart = $('chart'); chart.replaceChildren();
  if (!valid.length) {
    chart.appendChild(node('div', result ? '그래프에 표시할 정상 서열이 없습니다.' : '분석 결과가 여기에 표시됩니다.', 'chart-empty'));
    renderFocus(); return;
  }
  const minimum = isCharge ? 2.5 : 0.6;
  const maximum = Math.max(...valid.map(row => Math.abs(Number(row[metric]))));
  const step = 10 ** Math.floor(Math.log10(Math.max(maximum, minimum))) / 2;
  const bound = maximum <= minimum ? minimum : Number((Math.ceil(maximum / step) * step).toPrecision(8));
  for (const record of valid) {
    const sub = result.changes[record.record_no];
    const val = Number(record[metric]);
    const row = node(sub ? 'button' : 'div', undefined, 'graph-row');
    const label = node('span', sub ? changeLabel(sub) : '기준', sub ? 'graph-label' : 'graph-label ref');
    row.title = record.sequence_id;
    if (sub) {
      row.type = 'button';
      row.classList.add('selectable');
      row.classList.toggle('selected-row', record.record_no === selected);
      row.setAttribute('aria-pressed', String(record.record_no === selected));
      row.setAttribute('aria-label', record.sequence_id + ' · ' + changeLabel(sub) + ' 비교');
      row.onclick = () => pick(record.record_no);
      if (record.sequence_id !== changeLabel(sub) && record.sequence_id !== 'variant_' + changeLabel(sub)) {
        label.appendChild(node('small', record.sequence_id, 'graph-id'));
      }
    } else {
      row.classList.add('baseline');
    }
    const track = node('div', undefined, 'track'); track.setAttribute('aria-hidden','true');
    const bar = node('div', undefined, 'bar' + (val >= 0 ? ' positive' : ''));
    bar.style.width = `${Math.abs(val) / bound * 50}%`;
    bar.style[val < 0 ? 'right' : 'left'] = '50%';
    track.appendChild(bar); row.append(label, track, node('span', sign(val), 'value')); chart.appendChild(row);
  }
  const axis = node('div', undefined, 'axis'); axis.setAttribute('aria-hidden','true');
  const ticks = node('div', undefined, 'ticks'); ticks.append(node('span', `−${bound}`), node('span','0'), node('span',`+${bound}`));
  axis.appendChild(ticks); chart.appendChild(axis); renderFocus();
}
function renderTable() {
  const rows = result?.rows || [];
  const tbody = $('rows'); tbody.replaceChildren();
  $('table-count').textContent = rows.length ? `${rows.length}개 서열` : '';
  for (const r of rows) {
    const tr = document.createElement('tr'), ok = r.status === 'ok';
    const seq = node('td', undefined, 'seq');
    const sub = result.changes[r.record_no];
    if (ok && sub) {
      let cursor = 0;
      for (const site of sub) {
        const i = site.position - 1;
        seq.append(document.createTextNode(r.sequence.slice(cursor,i)), node('mark', r.sequence[i]));
        cursor = i + 1;
      }
      seq.append(document.createTextNode(r.sequence.slice(cursor)));
    } else {seq.textContent = r.sequence || '—';}
    tr.append(node('td', r.sequence_id || '(ID 없음)', 'id'), seq,
      node('td', r.aa_length, 'num'), node('td', ok ? r.K_count : '—','num'), node('td', ok ? r.E_count : '—','num'),
      node('td', ok ? sign(Number(r.charge_pH7)) : '—','num'), node('td', ok ? sign(Number(r.gravy)) : '—','num'),
      node('td', ok ? '정상' : errorLabels[r.status] || r.status, ok ? 'ok' : 'bad'));
    tbody.appendChild(tr);
  }
}
function controls() {
  for (const id of ['run','reset','upload','fasta','file-input','open-design','chem-example','fold-example']) $(id).disabled = busy;
  $('run').disabled = busy || !$('fasta').value.trim();
  for (const id of ['csv','png']) $(id).disabled = busy || !result;
  $('run').setAttribute('aria-busy',String(busy));
}
function recCount() {return ($('fasta').value.match(/^>/gm) || []).length;}
function edit(name) {
  result = null; selected = null; pageStart = 0; makeSequence();
  if (name) $('filename').textContent = name;
  $('record-count').textContent = `서열 ${recCount()}개`;
  status($('fasta').value.trim() ? '분석 실행을 눌러 현재 입력을 계산하세요.' : 'FASTA를 입력하거나 예제를 복원하세요.');
  renderChart(); renderTable(); controls();
}
let exportUrl = null;
function showExport(blob, name, csvText) {
  exportUrl = URL.createObjectURL(blob);
  $('export-title').textContent = name;
  const view = $('export-preview');
  view.replaceChildren();
  if (csvText !== undefined) {
    view.appendChild(node('pre', csvText));
  } else {
    const image = new Image();
    image.alt = '현재 입력에 대한 pH 7 추정 순전하와 GRAVY 비교 그래프';
    image.src = exportUrl;
    view.appendChild(image);
  }
  const link = $('save-file');
  link.href = exportUrl; link.download = name;
  $('export-dialog').showModal();
}
$('close-export').onclick = () => $('export-dialog').close();
$('export-dialog').onclose = () => {
  if (exportUrl) URL.revokeObjectURL(exportUrl);
  exportUrl = null; $('save-file').removeAttribute('href'); $('export-preview').replaceChildren();
};
function stopWorker() {
  clearTimeout(timeout); if (worker) worker.terminate(); worker = null;
}
function handleFailure(action, reason) {
  stopWorker(); busy=false;
  // PNG 내보내기 실패 뒤 다음 내보내기에서 다시 계산할 수 있도록 결과 연결을 초기화한다.
  result=null; selected=null; pageStart=0; makeSequence(); renderChart(); renderTable(); controls();
  let message = '실행 환경을 불러오지 못했습니다. 분석 실행을 눌러 다시 시도하세요.';
  if (reason.includes('FASTA must start')) message='첫 줄에 >reference처럼 >로 시작하는 FASTA 헤더가 필요합니다.';
  else if (reason.includes('No FASTA records')) message='분석할 FASTA 레코드가 없습니다.';
  else if (action === 'png') message='그림 저장에 실패했습니다. 분석을 다시 실행한 뒤 저장하세요.';
  if (reason.includes('timeout')) message='준비 시간이 길어져 실행이 중단됐습니다. 분석 실행으로 다시 시도하세요.';
  status(message, true); console.warn(reason);
}
function dispatch(action) {
  if (busy) return;
  if (action === 'run') {
    if (!$('fasta').value.trim()) {edit(); return;}
    if (recCount() > 100) {status('한 번에 100개 이하의 서열을 입력하세요.',true); return;}
  } else if (!result) return;
  busy=true; controls();
  status(action === 'png' ? 'Matplotlib으로 PNG를 만드는 중입니다…' : worker ? '입력한 서열을 계산하는 중입니다…' : '첫 실행에 필요한 Python을 불러오는 중입니다…');
  try {
    worker ??= new Worker('./worker.js');
    worker.onerror = event => handleFailure(action, event.message || 'Worker failure');
    worker.onmessageerror = () => handleFailure(action, 'Message failure');
    worker.onmessage = ({data}) => {
      clearTimeout(timeout);
      if (data.type === 'failure') {handleFailure(action, data.reason); return;}
      busy=false;
      if (data.type === 'results') {
        result = data; const count = data.rows.filter(r => r.status === 'ok').length;
        status(`분석 완료 · 정상 ${count}개${data.rows.length - count ? ` · 오류 ${data.rows.length-count}개` : ''}`, count !== data.rows.length);
        const firstVariant = data.rows.find(r => data.changes[r.record_no]);
        pick(data.changes[selected] ? selected : firstVariant?.record_no || null); renderTable();
      } else if (data.type === 'png') {
        showExport(new Blob([data.png],{type:'image/png'}),'peptide_comparison.png'); status('그래프 PNG가 준비됐습니다.');
      }
      controls();
    };
    timeout = setTimeout(() => handleFailure(action, 'timeout'), 120000);
    worker.postMessage({action, fasta: action === 'run' ? $('fasta').value : undefined});
  } catch (error) {handleFailure(action, String(error));}
}
$('run').onclick=()=>dispatch('run'); $('png').onclick=()=>dispatch('png');
$('csv').onclick=()=>{if(result) showExport(new Blob([result.csv], {type:'text/csv;charset=utf-8'}),'summary.csv',result.csv);};
$('reset').onclick=()=>{$('fasta').value=example; edit('peptides.fasta'); dispatch('run');};
$('fasta').addEventListener('input',()=>edit('편집한 서열'));
$('upload').onclick=()=>$('file-input').click();
$('file-input').onchange=async event=>{
  const file=event.target.files[0]; event.target.value=''; if (!file) return;
  if(file.size > 32768) {status('32 KB 이하의 FASTA 파일을 선택하세요.',true); return;}
  busy=true; controls();
  try {const text=await file.text(); $('fasta').value=text.replace(/^\uFEFF/,''); busy=false; edit(file.name);}
  catch {busy=false; controls(); status('파일을 읽을 수 없습니다. 다시 선택하세요.',true);}
};
for (const [id,key] of [['charge','charge_pH7'],['gravy','gravy']]) $(id).onclick=()=>{metric=key; renderChart();};
$('open-method').onclick=()=>$('method').showModal(); $('close-method').onclick=()=>$('method').close();
$('prev-page').onclick = () => {pageStart -= pageSize; makeSequence(); renderFocus();};
$('next-page').onclick = () => {pageStart += pageSize; makeSequence(); renderFocus();};
function useExample(fasta, filename) {
  $('fasta').value = fasta;
  edit(filename);
  dispatch('run');
}
$('chem-example').onclick = () => useExample(example, 'peptides.fasta');
$('fold-example').onclick = () => useExample(turnFasta, 'trpzip.fasta');
$('story-variant').onchange = event => pick(event.target.value);
if (new URLSearchParams(location.search).get('example') === 'trpzip') useExample(turnFasta, 'trpzip.fasta');
else { edit(); dispatch('run'); }
