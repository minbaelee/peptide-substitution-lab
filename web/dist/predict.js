import {readStructure, fit} from './predict-geometry.mjs';
const $ = id => document.getElementById(id);
const cache = new Map();
let timer, request, viewer, urls = [], generation = 0;

function sequence(raw) {
  const lines = raw.trim().split(/\r?\n/);
  if (lines[0].startsWith('>')) lines.shift();
  const seq = lines.join('').replace(/\s/g,'').toUpperCase();
  if (!/^[ACDEFGHIKLMNPQRSTVWY]{4,40}$/.test(seq)) throw Error('각 칸에 표준 아미노산 4~40개 또는 단일 FASTA 레코드를 입력하세요.');
  return seq;
}

async function predict(seq, signal) {
  if (cache.has(seq)) return cache.get(seq);
  const response = await fetch('https://api.esmatlas.com/foldSequence/v1/pdb/', {
    method:'POST', headers:{'Content-Type':'text/plain'}, body:seq, signal, credentials:'omit', referrerPolicy:'no-referrer'
  });
  if (!response.ok) throw Error('예측 서버가 응답하지 못했습니다 (HTTP ' + response.status + ').');
  const pdb = await response.text();
  const structure = {...readStructure(pdb, seq), pdb};
  if (cache.size >= 16) cache.delete(cache.keys().next().value);
  cache.set(seq, structure);
  return structure;
}

function transformed(pdb, transform) {
  return pdb.split('\n').map(line => {
    if (!line.startsWith('ATOM  ')) return line;
    const point = [30,38,46].map(start=>Number(line.slice(start,start+8)));
    return line.slice(0,30) + transform(point).map(v=>v.toFixed(3).padStart(8)).join('') + line.slice(54);
  }).join('\n');
}

function mode(selected) {
  document.querySelectorAll('[data-mode]').forEach(btn=>btn.setAttribute('aria-pressed',String(btn.dataset.mode===selected)));
  if (!viewer) return;
  viewer.getModels().forEach((model,i)=>{
    if (selected==='both' || selected===(i===0?'ref':'alt')) model.show();
    else model.hide();
  });
  viewer.render();
}
function display(a,b,changes,sameLength) {
  let transform;
  if (sameLength) {
    const aligned = fit(a.xyz,b.xyz);
    transform = aligned.transform;
    $('summary').textContent = '같은 번호의 Cα를 겹친 뒤 두 예측 구조의 RMSD는 ' + aligned.rmsd.toFixed(2) + ' Å입니다. 값이 작을수록 대응하는 주사슬 위치가 가깝습니다.';
  } else {
    const dx = Math.max(...a.xyz.map(p=>p[0]))-Math.min(...b.xyz.map(p=>p[0]))+12;
    transform = ([x,y,z])=>[x+dx,y,z];
    $('summary').textContent = '길이가 달라 두 모델을 나란히 표시합니다. 잔기 대응 관계가 정해져야 RMSD를 해석할 수 있습니다.';
  }
  const score = model => model.confidence===null?'정보 없음':model.confidence.toFixed(1)+'/100';
  $('confidence').textContent = '평균 잔기 신뢰도(pLDDT) · 기준 '+score(a)+' · 비교 '+score(b)+'. 신뢰도가 낮으면 그림에서 보이는 차이도 조심스럽게 해석하세요.';
  $('result').hidden=false;
  [a,b].forEach((s,i)=>{
    const url=URL.createObjectURL(new Blob([s.pdb],{type:'text/plain'}));
    urls.push(url);
    $(i===0?'saveRef':'saveAlt').href=url;
  });
  try {
    viewer ??= window.$3Dmol.createViewer($('scene'),{backgroundColor:'white'});
    viewer.removeAllModels();
    [a,b].forEach((s,i)=>{
      const model=viewer.addModel(i===0?s.pdb:transformed(s.pdb,transform),'pdb');
      model.setStyle({}, {cartoon:{color:i===0?'#00887c':'#9e4178'},stick:{radius:0.1,color:i===0?'#00887c':'#9e4178'}});
      if(changes.length) viewer.addStyle({model:i,atom:'CA',resi:changes.map(pos=>s.numbers[pos])},{sphere:{radius:0.7,color:'#e48a28'}});
    });
    viewer.resize();viewer.zoomTo();mode('both');
    $('legend').textContent='드래그로 회전하고 휠로 확대하세요.';
  } catch {
    $('legend').textContent='이 브라우저에서 3D 표시를 시작하지 못했습니다. 아래에서 구조 좌표를 저장할 수 있습니다.';
  }
}
function schedule() {
  const current=++generation;
  clearTimeout(timer);request?.abort();
  urls.forEach(url=>URL.revokeObjectURL(url));urls=[];
  $('result').hidden=true;$('retry').hidden=true;$('diff').textContent='';
  if (!$('ref').value.trim() || !$('alt').value.trim()) {
    $('status').textContent='비교하려는 두 서열을 모두 입력하세요.';return;
  }
  let ref,alt;
  try {ref=sequence($('ref').value);alt=sequence($('alt').value);}
  catch(error){$('status').textContent=error.message;return;}
  const sameLength=ref.length===alt.length;
  const changes=sameLength?[...ref].flatMap((aa,i)=>aa===alt[i]?[]:[i]):[];
  $('diff').textContent=sameLength?(changes.length?'서열 차이 · '+changes.map(i=>ref[i]+(i+1)+alt[i]).join(', '):'두 서열이 같습니다.'):'기준 '+ref.length+'개 · 비교 '+alt.length+'개';
  $('status').textContent='입력이 끝나면 자동으로 예측을 시작합니다.';
  timer=setTimeout(async()=>{
    const controller=new AbortController();request=controller;
    const timeout=setTimeout(()=>controller.abort(),120000);
    try {
      $('status').textContent='기준 서열의 구조를 불러오는 중…';
      const a=await predict(ref,controller.signal);
      if(current!==generation)return;
      $('status').textContent='비교 서열의 구조를 불러오는 중…';
      const b=await predict(alt,controller.signal);
      if(current!==generation)return;
      display(a,b,changes,sameLength);
      $('status').textContent='두 서열과 예측 좌표가 일치하는지 확인했습니다.';
    } catch(error) {
      if(current!==generation)return;
      $('status').textContent=error.name==='AbortError'?'서버 응답 시간이 초과되었습니다.':error.message==='Failed to fetch'?'예측 서버에 연결되지 않았습니다.':error.message;
      $('retry').hidden=false;
    } finally {clearTimeout(timeout);}
  },1200);
}
for(const id of ['ref','alt']) $(id).addEventListener('input',schedule);
$('retry').onclick=schedule;
$('example').onclick=()=>{$('ref').value='SWTWEGNKWTWK';$('alt').value='SWTWENGKWTWK';schedule();};
document.querySelectorAll('[data-mode]').forEach(btn=>btn.onclick=()=>mode(btn.dataset.mode));
const pair=new URLSearchParams(location.hash.slice(1));
if(pair.has('ref')&&pair.has('alt')){$('ref').value=pair.get('ref');$('alt').value=pair.get('alt');schedule();}
