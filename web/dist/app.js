'use strict';
const $ = id => document.getElementById(id);
const example = $('fasta').defaultValue;
const ref = 'AKLEVGSFDAKL';
const variants = {
  K2E: {pos: 2, from: '라이신', to: '글루탐산'},
  L3D: {pos: 3, from: '류신', to: '아스파트산'},
  E4K: {pos: 4, from: '글루탐산', to: '라이신'},
  S7L: {pos: 7, from: '세린', to: '류신'}
};
const errorLabels = {
  empty_sequence: '빈 서열', invalid_character: '비표준 문자', unknown_id: '설계에 없는 ID',
  duplicate_id: '중복 ID', length_mismatch: '길이 불일치', reference_mismatch: '기준 서열 불일치',
  not_single_substitution: '단일 치환 조건 위반', mutation_label_mismatch: '치환 위치·잔기 불일치'
};
let selected = 'K2E', metric = 'charge_pH7', result = null, busy = false, worker = null, timeout;
function node(tag, text, cls) {
  const el = document.createElement(tag);
  if (text !== undefined) el.textContent = text;
  if (cls) el.className = cls;
  return el;
}
function shortId(row) {return row.sequence_id.replace(/^variant_/, '');}
function sign(value) {return (value > 0 ? '+' : '') + value.toFixed(4).replace('-', '−');}
function status(text, isError = false) {
  $('status').textContent = text;
  $('status').classList.toggle('error', isError);
}
function pick(key) {
  selected = key;
  for (const button of $('residues').querySelectorAll('button')) {
    const active = button.dataset.key === key;
    button.classList.toggle('selected', active);
    button.setAttribute('aria-pressed', String(active));
  }
  $('site-choice').textContent = selected;
  renderChart();
}
function makeSequence() {
  [...ref].forEach((aa, i) => {
    const key = Object.keys(variants).find(k => variants[k].pos === i + 1);
    const el = node(key ? 'button' : 'span', undefined, 'residue' + (key ? ' pick' : ''));
    el.append(node('strong', aa), node('small', String(i + 1)));
    if (key) {
      el.type = 'button'; el.dataset.key = key;
      el.setAttribute('aria-label', `${i + 1}번 ${key} 치환 선택`);
      el.title = `${key} · ${variants[key].from} → ${variants[key].to}`;
      el.addEventListener('click', () => pick(key));
    }
    $('residues').appendChild(el);
  });
  pick(selected);
}
function renderFocus(valid) {
  const choice = variants[selected];
  $('focus-title').textContent = `${selected}  ·  ${choice.pos}번 ${choice.from} → ${choice.to}`;
  const base = valid.find(r => r.sequence_id === 'reference');
  const changed = valid.find(r => shortId(r) === selected);
  if (!result) {$('focus-text').textContent = '분석을 실행하면 선택한 치환의 기준 대비 변화량이 표시됩니다.'; return;}
  if (!base || !changed) {$('focus-text').textContent = `변화량을 비교하려면 정상 상태의 reference와 variant_${selected}가 모두 필요합니다.`; return;}
  const dq = Number(changed.charge_pH7) - Number(base.charge_pH7);
  const dg = Number(changed.gravy) - Number(base.gravy);
  const explain = {
    K2E: '양전하성 K가 음전하성 E로 바뀝니다. 소수성 점수는 −3.9에서 −3.5로 조금 높아집니다.',
    E4K: '음전하성 E가 양전하성 K로 바뀝니다. 소수성 점수는 −3.5에서 −3.9로 조금 낮아집니다.',
    L3D: '비극성 L을 산성 D로 바꾸면 소수성 점수가 낮아지고 음전하 기여가 늘어납니다.',
    S7L: '두 측쇄는 이 모형에서 전하에 기여하지 않습니다. L의 소수성 점수가 더 높아 GRAVY는 증가합니다.'
  };
  $('focus-text').replaceChildren(node('strong', `Δ순전하 ${sign(dq)} e　·　ΔGRAVY ${sign(dg)}`), node('br'), document.createTextNode(explain[selected]));
}
function renderChart() {
  const valid = (result?.rows || []).filter(r => r.status === 'ok');
  const isCharge = metric === 'charge_pH7';
  $('chart-description').textContent = isCharge ? 'pH 7에서 펩타이드가 띠는 추정 순전하 (e)' : 'Kyte–Doolittle 척도의 평균 소수성 점수';
  $('charge').setAttribute('aria-pressed', String(isCharge)); $('gravy').setAttribute('aria-pressed', String(!isCharge));
  const chart = $('chart'); chart.replaceChildren();
  if (!valid.length) {
    chart.appendChild(node('div', result ? '그래프에 표시할 정상 서열이 없습니다.' : '분석 결과가 여기에 표시됩니다.', 'chart-empty'));
    renderFocus(valid); return;
  }
  // 비교를 위해 같은 지표에서는 부분 데이터에도 동일한 축 범위를 사용한다.
  const bound = isCharge ? 2.5 : 0.6;
  for (const record of valid) {
    const key = shortId(record), val = Number(record[metric]);
    const row = node('div', undefined, 'graph-row' + (key === selected ? ' selected-row' : '') + (key === 'reference' ? ' baseline' : ''));
    const label = node('span', key === 'reference' ? '기준' : key, 'graph-label' + (key === 'reference' ? ' ref' : ''));
    const track = node('div', undefined, 'track'); track.setAttribute('aria-hidden','true');
    const bar = node('div', undefined, 'bar' + (val >= 0 ? ' positive' : ''));
    bar.style.width = `${Math.abs(val) / bound * 50}%`;
    bar.style[val < 0 ? 'right' : 'left'] = '50%';
    track.appendChild(bar); row.append(label, track, node('span', sign(val), 'value')); chart.appendChild(row);
  }
  const axis = node('div', undefined, 'axis'); axis.setAttribute('aria-hidden','true');
  const ticks = node('div', undefined, 'ticks'); ticks.append(node('span', `−${bound}`), node('span','0'), node('span',`+${bound}`));
  axis.appendChild(ticks); chart.appendChild(axis); renderFocus(valid);
}
function renderTable() {
  const rows = result?.rows || [];
  const tbody = $('rows'); tbody.replaceChildren();
  $('table-count').textContent = rows.length ? `${rows.length}개 서열` : '';
  for (const r of rows) {
    const tr = document.createElement('tr'), ok = r.status === 'ok';
    const seq = node('td', undefined, 'seq');
    const sub = variants[shortId(r)];
    if (ok && sub) {
      const i = sub.pos - 1;
      seq.append(document.createTextNode(r.sequence.slice(0,i)), node('mark', r.sequence[i]), document.createTextNode(r.sequence.slice(i+1)));
    } else {seq.textContent = r.sequence || '—';}
    tr.append(node('td', r.sequence_id || '(ID 없음)', 'id'), seq,
      node('td', r.aa_length, 'num'), node('td', ok ? r.K_count : '—','num'), node('td', ok ? r.E_count : '—','num'),
      node('td', ok ? sign(Number(r.charge_pH7)) : '—','num'), node('td', ok ? sign(Number(r.gravy)) : '—','num'),
      node('td', ok ? '정상' : errorLabels[r.status] || r.status, ok ? 'ok' : 'bad'));
    tbody.appendChild(tr);
  }
}
function controls() {
  for (const id of ['run','reset','upload','fasta','file-input']) $(id).disabled = busy;
  $('run').disabled = busy || !$('fasta').value.trim();
  for (const id of ['csv','png']) $(id).disabled = busy || !result;
  $('run').setAttribute('aria-busy',String(busy));
}
function recCount() {return ($('fasta').value.match(/^>/gm) || []).length;}
function edit(name) {
  result = null;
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
  result=null; renderChart(); renderTable(); controls();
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
        if (!data.rows.some(r => r.status === 'ok' && shortId(r) === selected)) {
          const firstVariant=data.rows.find(r => r.status === 'ok' && variants[shortId(r)]);
          if(firstVariant) selected=shortId(firstVariant);
        }
        pick(selected); renderTable();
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
makeSequence(); edit(); dispatch('run');
