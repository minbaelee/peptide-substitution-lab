'use strict';
const el = id => document.getElementById(id);
const worker = new Worker('./worker.js');
let request = 0;
let result;
let csv = '';
let name = '';
let preferred = '';
let page = 0;
const pageSize = 20;
const format = (value, digits = 2) => value == null ? '—' : Number(value).toLocaleString('ko-KR', {maximumFractionDigits:digits});
const prettyKd = value => value.toLocaleString('ko-KR', {maximumSignificantDigits:5});
const pageError = msg => {el('status').classList.add('error'); el('status').textContent = msg;};
function busy(message) {
  el('status').classList.remove('error');
  el('status').textContent = message;
  el('results').hidden = true;
  return ++request;
}
function run(text, label, reference, comparison) {
  const ticket = busy('측정값과 서열 지표를 비교하고 있습니다.');
  csv = text; name = label; preferred = comparison || '';
  worker.postMessage({action:'affinity', ticket, csv:text, reference});
}
async function loadSample() {
  const ticket = busy('논문 데이터를 여는 중입니다.');
  try {
    const response = await fetch('./affinity_example.csv');
    if (!response.ok) throw Error('논문 데이터 파일을 열 수 없습니다.');
    const text = await response.text();
    if (ticket === request) run(text, '논문 예제 · MBP–N2P2', 'HFFTRF', 'HFFTRL');
  } catch (error) {if (ticket === request) pageError(error.message);}
}
function table(container, headings, rows) {
  const t = document.createElement('table');
  const header = t.createTHead().insertRow();
  for (const name of headings) {
    const th = document.createElement('th'); th.scope = 'col'; th.textContent = name; header.append(th);
  }
  const body = t.createTBody();
  for (const values of rows) {
    const tr = body.insertRow();
    for (const value of values) tr.insertCell().textContent = value;
  }
  container.replaceChildren(t);
}
function showComparison() {
  const reference = result.rows.find(row => row.sequence_id === result.reference_id);
  const other = result.rows.find(row => row.sequence_id === el('other').value);
  el('ref-model').href = './structure.html#' + new URLSearchParams({seq:reference.sequence});
  el('var-model').href = './structure.html#' + new URLSearchParams({seq:other.sequence,ref:reference.sequence});
  table(el('pairTable'), ['구분','서열','Kd (µM)','순전하 (e)','GRAVY'], [reference,other].map((r,i) =>
    [i ? '비교' : '기준',r.sequence,prettyKd(r.kd_uM),format(r.charge_pH7,4),format(r.gravy,4)]));
  const sites = other.differences == null ? '길이가 다릅니다.' : '서로 다른 자리 '+other.differences+'개.';
  const ratio = other.kd_ratio;
  const relationship = other.kd_uM === reference.kd_uM ? '측정 Kd가 같습니다.' :
    (ratio == null ? 'log₂(Kd 비) '+format(other.log2_kd_ratio,2) :
      'Kd 비 '+ratio.toLocaleString('ko-KR',{maximumSignificantDigits:3})+'배')+
    (other.kd_uM > reference.kd_uM ? ' · 비교 서열의 측정 Kd가 더 큽니다.' : ' · 비교 서열의 측정 Kd가 더 작습니다.');
  el('contrast').textContent = sites+' '+relationship;
  plot();
}
function plot() {
  const metric = el('metric').value;
  const xs = result.rows.map(r=>r[metric]);
  const ys = result.rows.map(r=>Math.log10(r.kd_uM));
  const extent = values => {
    let low = Infinity, high = -Infinity;
    for (const value of values) {low = Math.min(low,value); high = Math.max(high,value);}
    return low === high ? [low-.5, high+.5] : [low, high];
  };
  const [x0,x1] = extent(xs), [y0,y1] = extent(ys);
  const c = el('scatter'), ctx = c.getContext('2d');
  const left=88, right=680, top=22, bottom=272;
  const x = a => left+(a-x0)/(x1-x0)*(right-left);
  const y = a => bottom-(a-y0)/(y1-y0)*(bottom-top);
  ctx.clearRect(0,0,c.width,c.height); ctx.font='18px system-ui'; ctx.lineWidth=1;
  for (let i=0;i<5;i++) {
    const u=i/4, yi=bottom-u*(bottom-top);
    ctx.strokeStyle='#d9e4dd'; ctx.beginPath(); ctx.moveTo(left,yi); ctx.lineTo(right,yi); ctx.stroke();
    ctx.fillStyle='#405d51'; ctx.textAlign='right';
    ctx.fillText(format(y0+u*(y1-y0),2),left-8,yi+6);
    ctx.textAlign='center'; ctx.fillText(format(x0+u*(x1-x0),2),left+u*(right-left),bottom+24);
  }
  ctx.fillStyle='rgba(13,119,88,.55)';
  for (let i=0;i<xs.length;i++){ctx.beginPath();ctx.arc(x(xs[i]),y(ys[i]),4.4,0,2*Math.PI);ctx.fill();}
  ctx.strokeStyle='#8a3d13'; ctx.lineWidth=3;
  for (const [i,r] of result.rows.entries()) {
    if(r.sequence_id === el('other').value || r.sequence_id === result.reference_id) {
      ctx.beginPath();ctx.arc(x(xs[i]),y(ys[i]),7,0,2*Math.PI);ctx.stroke();
    }
  }
  ctx.fillStyle='#264b3e';ctx.textAlign='center';ctx.fillText(el('metric').selectedOptions[0].text,(left+right)/2,325);
  ctx.save();ctx.translate(22,(top+bottom)/2);ctx.rotate(-Math.PI/2);ctx.fillText('log₁₀ Kd (µM)',0,0);ctx.restore();
  const rho=metric==='gravy'?result.rho_gravy:result.rho_charge;
  el('rho').textContent = rho == null ? '순위상관을 정의할 수 없습니다.' : '스피어만 순위상관 ρ = '+format(rho,3);
}
function showPage() {
  table(el('allTable'), ['ID','서열','Kd (µM)','GRAVY','순전하 (e)','차이 자리','Kd 비'],
    result.rows.slice(page*pageSize,(page+1)*pageSize).map(r=>[r.sequence_id,r.sequence,prettyKd(r.kd_uM),
      format(r.gravy,4),format(r.charge_pH7,4),format(r.differences),r.kd_ratio == null ? '—' : prettyKd(r.kd_ratio)]));
  el('pageNo').textContent = (page+1)+' / '+Math.ceil(result.n/pageSize);
  el('prev').disabled = !page; el('next').disabled = (page+1)*pageSize>=result.n;
}
function handleFailure(reason) {
  const label = reason.split('ValueError: ').pop().trim().split('\n')[0];
  pageError('분석을 완료하지 못했습니다. '+label);
  el('results').hidden=true;
}
worker.onmessage = ({data}) => {
  if (data.ticket !== request) return;
  if (data.type === 'failure') {handleFailure(data.reason); return;}
  result=data.result; page=0;
  for (const key of ['ref','other']) {
    el(key).replaceChildren(...result.rows.map(r=>new Option(r.sequence_id,r.sequence_id)));
  }
  el('ref').value = result.reference_id;
  el('other').value = result.rows.some(r=>r.sequence_id===preferred) ? preferred :
    (result.rows.find(r=>r.sequence_id!==result.reference_id)||result.rows[0]).sequence_id;
  el('dataset').textContent = name+' · '+format(result.n)+'개 서열';
  el('examples').hidden = name !== '논문 예제 · MBP–N2P2';
  if(data.distance.available) {
    table(el('distTable'), ['다른 자리','서열 쌍','중앙 배율'], data.distance.groups.map(g=>
      [g.differences,format(g.pairs),g.median_fold==null?'표시 범위 초과':format(g.median_fold,2)+'배']));
    const label = document.createElement('p'); label.className='note';label.textContent='전체 '+format(data.distance.n_pairs)+'쌍';
    el('distTable').append(label);
  } else {el('distTable').textContent=data.distance.reason;}
  el('results').hidden=false; el('status').textContent='분석 완료 · '+name; showComparison();showPage();
};
worker.onerror = () => handleFailure('분석 엔진을 읽지 못했습니다. 페이지를 다시 열어 주세요.');
el('ref').onchange = () => run(csv, name, el('ref').value, el('other').value);
el('other').onchange=showComparison;el('metric').onchange=plot;
function examplePair(id) {
  if (result.reference_id !== 'HFFTRF') run(csv,name,'HFFTRF',id);
  else {el('other').value=id; showComparison();}
}
el('oneSite').onclick=()=>examplePair('HFFTRL');
el('fourSites').onclick=()=>examplePair('AFDTYL');
el('next').onclick=()=>{page++;showPage();}; el('prev').onclick=()=>{page--;showPage();};
el('download').onclick=()=>{
  const keys=Object.keys(result.rows[0]);
  const cell=(v)=>{let s=String(v??'');if(typeof v==='string' && /^[=+@\-\t\r]/.test(s))s="'"+s;return '"'+s.replaceAll('"','""')+'"';};
  const text=[keys.join(','),...result.rows.map(r=>keys.map(k=>cell(r[k])).join(','))].join('\r\n');
  const url=URL.createObjectURL(new Blob(['\ufeff',text],{type:'text/csv;charset=utf-8'}));
  const a=document.createElement('a');a.href=url;a.download='affinity_results.csv';a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);
};
el('sample').onclick=loadSample;
el('custom').onclick=()=>{el('editor').showModal();el('csv').focus();};
el('close').onclick=()=>el('editor').close();
let fileName='', fileTicket=0;
el('csv').oninput=()=>{fileTicket++;fileName='';el('csv').setCustomValidity('');};
el('file').onchange=async()=>{
  const ticket=++fileTicket, file=el('file').files[0]; if(!file)return;
  try {
    if(file.size>1048576)throw Error('1 MiB 이하의 CSV를 선택하세요.');
    const contents=await file.text(); if(ticket!==fileTicket)return;
    el('csv').value=contents; fileName=file.name;el('csv').setCustomValidity('');
  }catch(error){if(ticket!==fileTicket)return;el('csv').setCustomValidity(error.message);el('csv').reportValidity();}
};
el('form').onsubmit=event=>{
  event.preventDefault();const text=el('csv').value;
  if(!text.trim()||new Blob([text]).size>1048576||text.trim().split(/\r?\n/).length>5001){
    el('csv').setCustomValidity('최대 1 MiB, 헤더를 제외하고 5,000줄 이내의 CSV를 입력하세요.');el('csv').reportValidity();return;
  }
  el('editor').close();run(text,fileName||'내 CSV');
};
loadSample();
