const residues = 'ALA:A ARG:R ASN:N ASP:D CYS:C GLU:E GLN:Q GLY:G HIS:H ILE:I LEU:L LYS:K MET:M PHE:F PRO:P SER:S THR:T TRP:W TYR:Y VAL:V';
const codes = Object.fromEntries(residues.split(' ').map(s => s.split(':')));
export function readStructure(pdb, seq) {
  const atoms = pdb.split(/\r?\n/).filter(l => l.startsWith('ATOM  ') && l.slice(12,16).trim()==='CA');
  if (atoms.map(l => codes[l.slice(17,20)]).join('')!==seq) throw Error('응답의 잔기와 입력 서열이 다릅니다.');
  const xyz = atoms.map(l => [30,38,46].map(i => l.slice(i,i+8).trim()).map(s=>s?Number(s):NaN));
  if (!xyz.every(p=>p.every(Number.isFinite))) throw Error('유효한 원자 좌표가 없습니다.');
  const b = atoms.map(l=>l.slice(60,66).trim()).map(s=>s?Number(s):NaN);
  const scale = Math.max(...b)<=1 ? 100 : 1;
  const confidence = b.every(v=>Number.isFinite(v)&&v>=0&&v<=100) ? b.reduce((s,v)=>s+v,0)*scale/b.length : null;
  return {xyz, confidence, numbers:atoms.map(l=>Number(l.slice(22,26)))};
}
const center = pts => [0,1,2].map(k=>pts.reduce((s,p)=>s+p[k],0)/pts.length);
export function fit(reference, variant) {
  const a=center(reference), b=center(variant), h=Array.from({length:3},()=>[0,0,0]);
  variant.forEach((p,k)=>{for(let i=0;i<3;i++) for(let j=0;j<3;j++) h[i][j]+=(p[i]-b[i])*(reference[k][j]-a[j]);});
  const [[x,y,z],[u,v,w],[r,s,t]]=h;
  const n=[[x+v+t,w-s,r-z,y-u],[w-s,x-v-t,y+u,r+z],[r-z,y+u,v-x-t,w+s],[y-u,r+z,w+s,t-x-v]];
  // Jacobi diagonalisation of Horn's symmetric quaternion matrix.
  const q=Array.from({length:4},(_,i)=>[0,1,2,3].map(j=>Number(i===j)));
  for(let step=0;step<70;step++){
    let i=0,j=1;
    for(let m=0;m<4;m++) for(let k=m+1;k<4;k++) if(Math.abs(n[m][k])>Math.abs(n[i][j])){i=m;j=k;}
    if(Math.abs(n[i][j])<1e-10) break;
    const theta=.5*Math.atan2(2*n[i][j],n[j][j]-n[i][i]), c=Math.cos(theta), d=Math.sin(theta);
    for(const row of n){const l=row[i],r=row[j];row[i]=c*l-d*r;row[j]=d*l+c*r;}
    for(let k=0;k<4;k++){const l=n[i][k],r=n[j][k];n[i][k]=c*l-d*r;n[j][k]=d*l+c*r;}
    for(const row of q){const l=row[i],r=row[j];row[i]=c*l-d*r;row[j]=d*l+c*r;}
  }
  const diag=n.map((row,i)=>row[i]), col=diag.indexOf(Math.max(...diag));
  const [e,f,g,k]=q.map(row=>row[col]);
  const rot=[[1-2*(g*g+k*k),2*(f*g-k*e),2*(f*k+g*e)],[2*(f*g+k*e),1-2*(f*f+k*k),2*(g*k-f*e)],[2*(f*k-g*e),2*(g*k+f*e),1-2*(f*f+g*g)]];
  const transform=p=>rot.map((row,i)=>a[i]+row.reduce((sum,v,j)=>sum+v*(p[j]-b[j]),0));
  const rmsd=Math.sqrt(variant.reduce((sum,p,i)=>sum+transform(p).reduce((ss,v,j)=>ss+(v-reference[i][j])**2,0),0)/variant.length);
  return {transform,rmsd};
}
