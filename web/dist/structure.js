'use strict';
const byId = id => document.getElementById(id);
const chainColors = ['#187f70','#4675ad','#a76080','#8b7436','#8064ae','#548747'];
const orange = '#d3722d', gold = '#f0b43d';
let viewer, model, home, current, worker, ticket = 0;
const initial = new URLSearchParams(location.hash.slice(1));
let reference = initial.get('ref') || '';
if (initial.has('seq')) byId('seq').value = initial.get('seq');
const residueKey = a => JSON.stringify([a.chain,a.resi,a.icode,a.resn]);
const chainName = chain => chain.trim() || '(사슬 ID 없음)';
const residueName = r => r.resn+' '+r.resi+(r.icode || '').trim();
function status(message, error=false) {
  byId('status').textContent = message;
  byId('status').classList.toggle('error',error);
}
function loadViewer() {
  if (!viewer) {
    const lib = window.$3Dmol || window['3Dmol'];
    if(!lib) throw new Error('3Dmol.js를 불러오지 못했습니다. 페이지를 다시 열어 주세요.');
    viewer = lib.createViewer(byId('viewer'),{backgroundColor:'#f1f6f4',antialias:true});
    if(!viewer) throw new Error('이 브라우저에서 WebGL 3D 화면을 열 수 없습니다.');
  }
}
function redraw() {
  const mode=byId('style').value;
  const sticks={stick:{radius:.15,colorscheme:'Jmol'},sphere:{scale:.22,colorscheme:'Jmol'}};
  model.setStyle({},sticks);
  if (mode==='cartoon') {
    for (const [chain, data] of current.chains) {
      if (data.hasRibbon) {
        model.setStyle({chain,hetflag:false},{cartoon:{color:data.color}});
      }
    }
  }
  if(current.changedAtoms.length) viewer.addStyle({index:current.changedAtoms},{
    stick:{radius:.22,color:orange},sphere:{scale:.25,color:orange}
  });
  const sel=current.residues.get(byId('residue').value);
  if(sel) viewer.addStyle({index:sel.indices},{stick:{radius:.25,color:gold},sphere:{scale:.27,color:gold}});
  viewer.render();
}
function chooseResidue(key) {
  const r=current.residues.get(key);
  byId('focus').disabled=!r;
  byId('selected').textContent = r ? '선택 · 사슬 '+chainName(r.chain)+' / '+residueName(r)+' · 금색으로 표시' :
    '구조에서 잔기를 클릭하거나 목록에서 선택하세요.';
  redraw();
}
function fillResidues(chain, key='') {
  const select=byId('residue');
  select.replaceChildren(new Option('전체 보기',''));
  for(const [k,r] of current.residues) {
    if(r.chain===chain) select.add(new Option(residueName(r),k));
  }
  select.value=key; chooseResidue(select.value);
}
function checkCoordinates(text) {
  let count=0;
  for(const line of text.split(/\r\n|\n|\r/)) {
    if(line.startsWith('ENDMDL') && count) break;
    if(!/^(ATOM  |HETATM)/.test(line)) continue;
    const xyz=[line.slice(30,38),line.slice(38,46),line.slice(46,54)];
    if(xyz.some(x=>!x.trim()||!Number.isFinite(Number(x))) || !/^-?\d+$/.test(line.slice(22,26).trim()))
      throw new Error('원자 좌표 또는 잔기 번호를 읽을 수 없습니다. PDB 고정 열 형식을 확인하세요.');
    if(++count>60000) throw new Error('첫 모델의 원자 좌표가 60,000개를 넘습니다. 작은 구조 파일을 선택하세요.');
  }
  if(!count) throw new Error('ATOM 또는 HETATM 좌표가 있는 PDB 파일을 선택하세요.');
}
function showStructure(text, info) {
  checkCoordinates(text);
  loadViewer();
  const next=viewer.addModel(text,'pdb',{keepH:true});
  const atoms=next.selectedAtoms({});
  if(!atoms.length) {viewer.removeModel(next);throw new Error('표시 가능한 원자 좌표가 없습니다.');}
  const groups=new Map(), residues=new Map(), changedAtoms=[];
  for(const a of atoms) {
    const chain=a.chain || ' ', k=residueKey(a);
    if(!groups.has(chain)) groups.set(chain,{color:chainColors[groups.size%chainColors.length],markers:0,hasRibbon:false});
    const g=groups.get(chain);
    if(!a.hetflag && ['CA',"O3'",'P'].includes(a.atom)) g.markers++;
    if(!residues.has(k)) residues.set(k,{chain,resi:a.resi,icode:a.icode,resn:a.resn,indices:[]});
    residues.get(k).indices.push(a.index);
    if(info.diff?.has(a.resi) || info.turn && (a.resi===6 || a.resi===7)) changedAtoms.push(a.index);
  }
  for (const g of groups.values()) g.hasRibbon=g.markers>=3;
  const hasRibbon=Array.from(groups.values()).some(g=>g.hasRibbon);
  if(model) viewer.removeModel(model);
  model=next;current={chains:groups,residues,changedAtoms};
  byId('style').options[1].disabled=!hasRibbon;
  byId('style').value=info.seq || !hasRibbon ? 'atoms':'cartoon';
  byId('kind').textContent=info.seq?'서열에서 생성한 예시 모형':'PDB 파일 좌표';
  byId('caption').textContent=info.title;
  const chains=byId('chain');
  chains.replaceChildren(...Array.from(groups.keys(),c=>new Option(chainName(c),c)));
  chains.disabled=false;byId('residue').disabled=false;
  const detail=byId('changes');
  detail.hidden=!info.diff?.size && !info.turn;
  detail.textContent=info.turn ? '주황색 · 사슬이 꺾이는 6·7번 잔기' : detail.hidden?'':'주황색 · 기준과 다른 자리 '+Array.from(info.diff).map(n=>info.base[n-1]+n+info.seq[n-1]).join(', ');
  model.setClickable({},true,a=>{
    const key=residueKey(a),r=residues.get(key);
    if(r){chains.value=r.chain;fillResidues(r.chain,key);}
  });
  fillResidues(chains.value);
  viewer.zoomTo();viewer.render();home=viewer.getView().slice();
  status(info.seq ? info.seq.length+'잔기 · '+info.backboneLabel+' 가정으로 만든 모형' :
    groups.size+'개 사슬 · '+atoms.length.toLocaleString('ko-KR')+'개 원자 · 첫 번째 모델');
}
function runSequence() {
  const turn=++ticket;
  const seq=byId('seq').value.replace(/\s+/g,'').toUpperCase();
  if(!/^[ACDEFGHIKLMNPQRSTVWY]{1,200}$/.test(seq)) {
    status('표준 아미노산 한 글자 기호로 1~200잔기를 입력하세요.',true);return;
  }
  const backbone=byId('backbone').value;
  status('서열에서 원자 좌표를 만드는 중입니다.');
  if(!worker) worker=new Worker('./structure-worker.js');
  worker.onerror=()=>{if(ticket===turn) status('서열 모형 계산을 시작하지 못했습니다. 페이지를 다시 열어 주세요.',true);};
  worker.onmessage=({data})=>{
    if(data.ticket!==ticket||turn!==ticket)return;
    try {
      if(data.error)throw new Error(data.error.split('\n').filter(Boolean).pop());
      const diff=new Set();
      if(reference.length===seq.length) {
        for (let i=0;i<seq.length;i++) if(seq[i]!==reference[i]) diff.add(i+1);
      }
      showStructure(data.pdb,{seq,base:reference,diff,title:seq.length<=26?seq:seq.slice(0,23)+'…',
        backboneLabel:byId('backbone').selectedOptions[0].textContent});
    } catch(error){status(error.message,true);}
  };
  worker.postMessage({ticket:turn,sequence:seq,backbone});
}
const examples = {
  '1UBQ':'유비퀴틴 · 1UBQ', '1LE0':'trpzip1 · GN · 1LE0', '1LE1':'trpzip2 · NG · 1LE1'
};
async function loadPdb(file, id='1UBQ') {
  const turn=++ticket;
  status('좌표 파일을 읽는 중입니다.');
  try {
    let text,title;
    if(file) {
      if (file.size>10*1024*1024) throw new Error('10 MiB 이하의 PDB 파일을 선택하세요.');
      text=await file.text();title=file.name;
    } else {
      const resp=await fetch('./'+id+'.pdb');if(!resp.ok)throw new Error('예제 좌표를 열 수 없습니다.');
      text=await resp.text();title=examples[id];
    }
    if(turn===ticket)showStructure(text,{title,turn:!file && id !== '1UBQ'});
  } catch(error){if(turn===ticket)status(error.message,true);}
}
byId('sequence-form').onsubmit=e=>{e.preventDefault();runSequence();};
for (const id of ['1LE0','1LE1']) byId(id).onclick=()=>loadPdb(null,id);
byId('example').onclick=()=>loadPdb(null);
byId('open').onclick=()=>byId('pdb').click();
byId('pdb').onchange=e=>{const file=e.target.files[0];if(file)loadPdb(file);e.target.value='';};
byId('style').onchange=()=>{if(model)redraw();};
byId('chain').onchange=e=>fillResidues(e.target.value);
byId('residue').onchange=e=>chooseResidue(e.target.value);
byId('focus').onclick=()=>{const r=current.residues.get(byId('residue').value);if(r){viewer.zoomTo({index:r.indices});viewer.render();}};
byId('in').onclick=()=>{if(model){viewer.zoom(1.3);viewer.render();}};
byId('out').onclick=()=>{if(model){viewer.zoom(1/1.3);viewer.render();}};
byId('fit').onclick=()=>{if(model){viewer.setView(home);viewer.render();}};
new ResizeObserver(()=>{if(viewer){viewer.resize();viewer.render();}}).observe(byId('viewer'));
const initialPdb=initial.get('pdb');
if (Object.hasOwn(examples,initialPdb)) loadPdb(null,initialPdb);
else runSequence();
