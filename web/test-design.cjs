// Run with: node --test test-design.cjs
const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');

const read = name => fs.readFileSync(path.join(__dirname, name), 'utf8');
const controls = new Map();
const context = vm.createContext({
  ResizeObserver: class { observe() {} },
  document: {getElementById(id) {
    if (!controls.has(id)) controls.set(id, {value:'',addEventListener(){}});
    return controls.get(id);
  }}
});
const script = read('peptide-scan.html').match(/<script>([\s\S]*?)<\/script>/)[1];
const loaded = [script,read('scan-visuals.js'),read('sidechains.js'),read('scan-structure.js')].join('\n');
const model = vm.runInContext(loaded + '\n;({parseComplex,indexCenters,alanineScan,substitutionScan,seqForSite,positionLookup,compareRanks,pairHundredths,pairOrder,chartValues,sensitivityOf,rankedCandidates,candidateSequence,coordinateModel})',context);
function setup(pdb,target,partner,start,end) {
  const chains = model.parseComplex(read('examples/'+pdb+'.pdb'));
  const sites = [...chains.get(partner).values()];
  const scan = model.alanineScan(sites.filter(s=>Number(s.num)>=start && Number(s.num)<=end),
    model.indexCenters(chains.get(target).values()));
  controls.get('target').value=target;
  controls.get('partner').value=partner;
  return {chains,sites,scan};
}
test('published coefficients and non-bonded cysteine',()=>{
  const i = aa => model.pairOrder.indexOf(aa);
  assert.equal(model.pairHundredths[i('W')][i('R')],857);
  assert.equal(model.pairHundredths[i('C')][i('C')],173);
  for(let a=0;a<20;a++)for(let b=0;b<20;b++)
    assert.equal(model.pairHundredths[a][b],model.pairHundredths[b][a]);
});
test('1JDH blind scan and matched manual F21 substitution calculation',()=>{
  const {scan} = setup('1JDH','A','B',17,21);
  const top=scan[0];
  assert.equal(top.site.num,'21');
  assert.equal(top.scores[1],259);
  assert.equal(top.near[1].length,1);
  assert.equal(top.near[1][0].aa,'R');
  const list=model.substitutionScan(top);
  assert.equal(list.length,19);
  assert.equal(list[0].aa,'W');
  // Table IV: W–R = 8.57, F–R = 4.49
  assert.equal(list[0].scores[1],857-449);
  assert.equal(list.filter(r=>r.aa==='F').length,0);
  assert.equal(scan.find(r=>r.site.num==='17').scores[1],null);
});
test('1A22 alanine validation states the coverage denominator',()=>{
  const {sites,scan}=setup('1A22','B','A',164,179);
  const kd=model.positionLookup(read('examples/1A22-kd.csv'),sites);
  const pairs=scan.filter(r=>r.scores[1]!==null && kd.has(r.site.num+':A')).map(r=>{
    const m=kd.get(r.site.num+':A');return {label:r.site.aa+r.site.num+'A', score:r.scores[1],obs:Math.log2(m.mutant/m.wt)};
  });
  assert.equal(kd.size,10);assert.equal(pairs.length,4);
  assert.match(model.compareRanks(pairs),/0\.80/);
});
test('1R0R single-site test: 19 measured variants, not a cross-site comparison',()=>{
  const {sites,scan,chains}=setup('1R0R','E','I',18,18);
  const kd=model.positionLookup(read('examples/1R0R-L18-kd.csv'),sites);
  const variants=model.substitutionScan(scan[0]);
  const pairs=variants.map(r=>{
    const m=kd.get('18:'+r.aa);
    return {label:'L18'+r.aa,score:r.scores[1],obs:Math.log2(m.wt/m.mutant)};
  });
  assert.equal(pairs.length,19);assert.equal(kd.size,19);
  assert.match(model.compareRanks(pairs),/-0\.04/);
  assert.match(model.compareRanks(pairs),/L18C \(모델 16위\)/);
  const context=model.seqForSite(sites,scan[0].site,chains.declared.get('I'));
  assert.equal(context.seq.length,51);assert.equal(context.index,12);
});
test('missing coordinates are not silently joined into a full chain',()=>{
  const sites=[{aa:'A',num:'1'},{aa:'F',num:'3'},{aa:'L',num:'4'}];
  assert.equal(model.seqForSite(sites,sites[1]).seq,'FL');
  assert.equal(model.seqForSite(sites,sites[1],'AGFL').index,2);
});
test('native alanine and known disulfides are not ranked as alanine substitutions',()=>{
  const {scan}=setup('1R0R','E','I',6,56);
  for(const site of scan.filter(r=>r.site.aa==='A'||r.site.linked))assert.equal(site.ranks[1],null);
  assert.equal(scan.find(r=>r.site.num==='16').site.linked,true);
});
test('ties share rank, no contact produces no prediction',()=>{
  const site={aa:'F',num:'1',center:[0,0,0]},same={...site,num:'2'};
  const target=model.indexCenters([{aa:'R',center:[5,0,0]}]);
  const ranked=model.alanineScan([site,same,{aa:'I',num:'3',center:[100,0,0]}],target);
  assert.equal(ranked[0].ranks[1],1);assert.equal(ranked[1].ranks[1],1);
  assert.equal(ranked[2].ranks[1],null);
});
test('heatmap separates WT, experimental gaps and measured zero',()=>{
  const {scan}=setup('1JDH','A','B',17,21);
  const top=scan[0];
  const predicted=model.chartValues(top,'model',new Map());
  assert.equal(new Set(predicted.map(item=>item.aa)).size,20);
  assert.equal(predicted.find(item=>item.aa==='F').wt,true);
  assert.equal(predicted.find(item=>item.aa==='W').value,4.08);
  const observed=model.chartValues(top,'kd',new Map([['21:A',{wt:1,mutant:4}],['21:C',{wt:1,mutant:1}]]));
  assert.equal(observed.find(item=>item.aa==='W').value,null);
  assert.equal(observed.find(item=>item.aa==='C').value,0);
  const sensitivity=model.sensitivityOf(observed);
  assert.equal(sensitivity.count,2);
  assert.equal(sensitivity.mean,1);
});
test('top substitutions produce a combined sequence and preserve template backbone',()=>{
  const {scan,sites,chains}=setup('1JDH','A','B',17,21);
  const top=model.rankedCandidates(scan,2);
  assert.equal(top.length,2);
  const f21=scan.find(row=>row.site.num==='21').site;
  const variants=[{site:f21,aa:'W'}, top.find(row=>row.site!==f21)];
  const sequence=model.candidateSequence(sites,chains.declared.get('B'),variants);
  assert.equal(sequence.changed.size,2);
  const structure=model.coordinateModel(read('examples/1JDH.pdb'),'A','B',variants);
  assert.equal(structure.skipped.length,0);
  const atom=(pdb,name)=>pdb.split('\n').find(line=>line.startsWith('ATOM  ') && line[21]==='B' &&
    line.slice(22,27).trim()==='21' && line.slice(12,16).trim()===name);
  assert.equal(atom(structure.pdb,'CA').slice(30,54),atom(read('examples/1JDH.pdb'),'CA').slice(30,54));
  assert.equal(atom(structure.pdb,'CH2').slice(17,20),'TRP');
  assert.match(structure.pdb,/^REMARK 900 TEMPLATE-BASED MUTATION MODEL/);
  const reloaded=model.parseComplex(structure.pdb);
  assert.deepEqual([...reloaded.keys()],['A','B']);
  assert.equal(reloaded.get('B').get('21').aa,'W');
});
