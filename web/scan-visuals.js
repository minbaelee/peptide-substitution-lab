'use strict';

const residueGroups = [
  {name:'소수성·비극성', aa:'AVLIMGP', color:'#d1ac6e'},
  {name:'방향족', aa:'FWY', color:'#b694d4'},
  {name:'극성', aa:'STCNQ', color:'#6ab59f'},
  {name:'양전하 계열', aa:'KRH', color:'#69a5dc'},
  {name:'음전하 계열', aa:'DE', color:'#db837b'}
];
const heatColumns = residueGroups.map(group => group.aa).join('');
const signedNumber = value => (value > 0 ? '+' : '') + value.toFixed(2);
const siteLabel = site => site.aa + site.num;

function clearMeasurements() {
  measuredKd = new Map();
  measuredText = '';
  el('mapMode').options[1].disabled = true;
  el('mapMode').value = 'model';
  el('designCheck').textContent = '';
  el('validationDetail').hidden = true;
  if (designRows.length) renderCharts();
}

function chartValues(row, mode, kd) {
  return [...heatColumns].map(aa => {
    if (aa === row.site.aa) return {aa, value:0, wt:true};
    const measured = mode === 'kd' ? kd.get(row.site.num + ':' + aa) : null;
    const predicted = mode === 'model' && !row.site.linked
      ? preferenceChange(row.site.aa, aa, row.near[nominal]) : null;
    const value = measured ? Math.log2(measured.wt) - Math.log2(measured.mutant)
      : predicted === null ? null : predicted / 100;
    return {aa, value, measured};
  });
}

function sensitivityOf(values) {
  const observed = values.filter(cell => !cell.wt && cell.value !== null);
  return {
    count: observed.length,
    mean: observed.length
      ? observed.reduce((sum, cell) => sum + Math.abs(cell.value), 0) / observed.length : null
  };
}

function chartColor(value, max) {
  const t = Math.abs(value) / max;
  const middle = [246,247,250];
  const end = value < 0 ? [37,104,167] : [173,42,74];
  const rgb = middle.map((channel,i) => Math.round(channel + (end[i] - channel) * t));
  return {background: 'rgb(' + rgb.join(',') + ')', color:t > .67 ? 'white' : '#122534'};
}

function chartHeader(row, text, className) {
  const th = document.createElement('th');
  th.textContent = text;
  if (className) th.className = className;
  row.append(th);
  return th;
}

function renderCharts() {
  if (!designRows.length) return;
  const mode = el('mapMode').value;
  const experimental = mode === 'kd';
  const positions = Array.from(complex.get(el('partner').value).values());
  const rowBySite = new Map(designRows.map(row => [row.site,row]));
  const rows = positions.filter(site => rowBySite.has(site)).map(site => {
    const values = chartValues(rowBySite.get(site),mode,measuredKd);
    return {site, values, sensitivity:sensitivityOf(values)};
  });
  let limit = 0, maxSensitivity = 0;
  for (const {values,sensitivity} of rows) {
    for (const cell of values) limit = Math.max(limit, Math.abs(cell.value ?? 0));
    maxSensitivity = Math.max(maxSensitivity, sensitivity.mean ?? 0);
  }

  const heatmap = el('heatmap');
  heatmap.replaceChildren();
  const header = heatmap.createTHead();
  const groupRow = header.insertRow();
  chartHeader(groupRow,'잔기','site').rowSpan = 2;
  for (const group of residueGroups) {
    const th = chartHeader(groupRow,group.name,'group');
    th.colSpan = group.aa.length;
    th.scope = 'colgroup';
    th.style.setProperty('--group-color',group.color);
  }
  const labelRow = header.insertRow();
  for (const aa of heatColumns) chartHeader(labelRow,aa,'aa-head').scope = 'col';
  const body = heatmap.createTBody();
  const plot = document.createDocumentFragment();

  for (const {site,values,sensitivity} of rows) {
    const tr = body.insertRow();
    tr.dataset.position = site.num;
    chartHeader(tr,siteLabel(site),'site').scope = 'row';
    for (const cell of values) {
      const button = document.createElement('button');
      button.type = 'button';
      button.className = 'heat-cell';
      button.dataset.aa = cell.aa;
      let detail = siteLabel(site) + ' → ' + cell.aa + ' · ';
      if (cell.wt) {
        button.classList.add('heat-wt');
        button.textContent = 'WT';
        detail = siteLabel(site) + ' · 원래 잔기 (WT), 기준값 0';
      } else if (cell.value === null) {
        button.classList.add('heat-missing');
        button.textContent = '–';
        detail += experimental ? '미측정' : '산출 불가';
      } else {
        Object.assign(button.style,chartColor(cell.value,limit || 1));
        detail += signedNumber(cell.value);
        if (cell.measured) detail += ' log₂ · Kd ' + cell.measured.wt + ' → ' + cell.measured.mutant + ' nM';
        else detail += ' 접촉 선호도 점수';
      }
      button.title = detail;
      button.setAttribute('aria-label',detail);
      button.addEventListener('click',() => {
        selectChartSite(site,cell.wt ? null : cell.aa);
        el('cellInfo').textContent = detail;
      });
      tr.insertCell().append(button);
    }
    const button = document.createElement('button');
    button.type = 'button';
    button.className = 'sense-column';
    button.dataset.position = site.num;
    const text = sensitivity.mean === null ? '–' : sensitivity.mean.toFixed(2);
    button.setAttribute('aria-label',siteLabel(site) + ' 민감도 ' + text + ', ' + sensitivity.count + '/19종');
    const value = document.createElement('span');
    value.textContent = text;
    const track = document.createElement('span');
    track.className = 'sense-track';
    const bar = document.createElement('span');
    bar.className = 'sense-bar';
    bar.style.height = (sensitivity.mean === null ? 0 : 100 * sensitivity.mean / (maxSensitivity || 1)) + '%';
    const label = document.createElement('span');
    label.textContent = siteLabel(site);
    if (!sensitivity.count) value.className = 'sense-missing';
    track.append(bar);
    button.append(value,track,label);
    button.addEventListener('click',() => selectChartSite(site));
    plot.append(button);
  }

  el('heatInfo').textContent = experimental
    ? '실험 log₂(WT Kd / 변이 Kd). +1은 친화도 2배, −1은 절반입니다.'
    : '6 Å 접촉 기준의 예측 점수. 양수(빨강)는 선호도 증가, 음수(파랑)는 감소를 뜻합니다.';
  const key = el('heatLegend');
  const scale = document.createElement('div');
  scale.className = 'heat-scale';
  const ramp = document.createElement('div');
  ramp.className = 'heat-gradient';
  scale.append(ramp);
  for (const text of [limit ? '−' + limit.toFixed(2) : '0','0',limit ? '+' + limit.toFixed(2) : '0']) {
    const tick = document.createElement('span');
    tick.textContent = text;
    scale.append(tick);
  }
  const swatches = document.createElement('div');
  for (const [cls,label] of [['heat-wt','WT'],['heat-missing',experimental ? '미측정' : '산출 불가']]) {
    const chip = document.createElement('span');
    chip.className = 'swatch ' + cls;
    swatches.append(chip,label);
  }
  if (!limit) scale.textContent = '표시할 0 이외의 변화량 없음';
  key.replaceChildren(scale,swatches);
  el('sensitivityInfo').textContent = (experimental ? '측정된 치환' : '계산 가능한 치환') +
    '의 평균 |변화량|입니다. WT는 제외합니다. ' +
    (experimental ? '측정된 종류 수가 적으면 위치 간 비교에 주의하세요.' : '막대가 높을수록 치환의 평균 영향이 큽니다.');
  el('sensitivityPlot').replaceChildren(plot);
  el('cellInfo').textContent = '칸을 선택하면 치환과 변화량을 확인할 수 있습니다.';
  refreshChartSelection();
}

function selectChartSite(site, aa) {
  const index = designRows.findIndex(row => row.site === site);
  if (chosenSite?.site !== site) {
    el('designSite').selectedIndex = index;
    showDesignSite();
  }
  if (aa) {
    el('designAA').value = aa;
    showDesignSequence();
  }
  refreshChartSelection();
}

function refreshChartSelection() {
  if (!chosenSite) return;
  const {site} = chosenSite;
  for (const row of el('heatmap').querySelectorAll('tr[data-position]')) {
    for (const cell of row.querySelectorAll('button')) {
      cell.setAttribute('aria-pressed',String(row.dataset.position === site.num && cell.dataset.aa === el('designAA').value));
    }
  }
  for (const button of el('sensitivityPlot').children) {
    button.setAttribute('aria-pressed',String(button.dataset.position === site.num));
  }
  const {mean,count} = sensitivityOf(chartValues(chosenSite,el('mapMode').value,measuredKd));
  el('sensitivityDetail').textContent = siteLabel(site) + ' · ' +
    (mean === null ? '민감도 산출 불가' : '평균 |변화량| ' + mean.toFixed(2)) +
    ' · ' + count + '/19종 사용';
}

el('openKd').onclick = () => { el('kdInput').open = true; };
el('mapMode').onchange = renderCharts;
el('designSite').onchange = () => { showDesignSite(); refreshChartSelection(); };
el('designAA').onchange = () => { showDesignSequence(); refreshChartSelection(); };
