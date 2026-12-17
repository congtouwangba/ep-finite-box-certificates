"use strict";
// Exact global minimum / runner-up in a finite (a,b,c) box, with cofactor coverage.
// Node: node global-minimum-cofactor.js '2^8192', --test, or --verify < certificate.json.
const ok=(q,m)=>{if(!q)throw Error(m)}, ab=x=>x<0n?-x:x;
const bits=x=>x===0n?0:ab(x).toString(2).length, clog=x=>bits(x-1n);
function gcd(a,b){while(b)[a,b]=[b,a%b];return ab(a)}
function fl(n,d){return n/d-(n%d<0n?1n:0n)}
const rnd=(n,d)=>fl(2n*n+d,2n*d), max=(a,b)=>a>b?a:b;
const dot=(a,b)=>a.reduce((s,x,j)=>s+x*b[j],0n), ns=a=>dot(a,a);
const sub=(a,b,k)=>a.map((x,j)=>x-k*b[j]), same=(a,b)=>a.every((x,j)=>x===b[j]);
const det=([a,b,c])=>a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
function isqrt(n){ok(n>=0n,"negative square root");if(n<2n)return n;
 let x=1n<<BigInt(Math.ceil(bits(n)/2));for(;;){const y=(x+n/x)>>1n;if(y>=x)return x;x=y;}
}
function gram([v,w,x]){
 const A=ns(v),B=dot(v,w),C=ns(w),F=dot(v,x),E=dot(w,x),D=A*C-B*B,N=A*E-B*F;
 ok(A>0n&&D>0n,"rank");return {A,B,C,F,D,N};
}
const lv=(G,j,s)=>j===1?4n*G.C>=3n*G.A:4n*G.A*s>=3n*G.D*G.D-4n*G.N*G.N;
function reduce(B){
 const V=B.map(x=>x.slice()), U=[[1n,0n,0n],[0n,1n,0n],[0n,0n,1n]], s=det(V)**2n;
 let k=1,iterations=0,swaps=0;
 while(k<3){
  iterations++;
  for(let j=k-1;j>=0;j--){const G=gram(V),z=k===1?rnd(G.B,G.A):j===1?rnd(G.N,G.D):rnd(G.F,G.A);
    if(z){V[k]=sub(V[k],V[j],z);U[k]=sub(U[k],U[j],z);}}
  if(lv(gram(V),k,s))k++;
  else{[V[k],V[k-1]]=[V[k-1],V[k]];[U[k],U[k-1]]=[U[k-1],U[k]];swaps++;k=Math.max(k-1,1);}
 }
 return {V,U,iterations,swaps};
}
const ceil=(n,d)=>-fl(-n,d), min=(a,b)=>a<b?a:b;
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
function eb(S){
 let lo=S,hi=S,f=1n;
 for(let j=1n;;j++){f*=j;let q=S/f;if(!q){hi+=2n;return[lo,hi]}lo+=q;hi+=q+1n}
}
function at(S,q){
 let lo=0n,hi=0n,t=q;
 for(let j=0n;;j++,t*=q*q){
  let p=S/((2n*j+1n)*t);
  if(!p){if(j%2n)lo--;else hi++;return[lo,hi]}
  if(j%2n){lo-=p+1n;hi-=p}else{lo+=p;hi+=p+1n}
 }
}
function model(H,s,synthetic=null){
 ok(H>=2n&&Number.isSafeInteger(s)&&s>=16,"height/guard");
 const h=clog(H),mb=3*h+s,W=1n<<BigInt(s),M=1n<<BigInt(mb);
 const sb=mb+clog(BigInt(mb+1))+24,S=1n<<BigInt(sb),e=eb(S);
 let pi;
 if(synthetic!==null){
  // H=2 precision stress case: beta=(3e-1)/2 +/- 2^(-N).
  const q=1n<<BigInt(synthetic.N),d=BigInt(synthetic.sign)*S;
  pi=[fl(3n*e[0]-S,2n)+fl(d,q),ceil(3n*e[1]-S,2n)+ceil(d,q)];
 }else{const x=at(S,5n),y=at(S,239n);pi=[16n*x[0]-4n*y[1],16n*x[1]-4n*y[0]];}
 const snap=I=>fl((I[0]+I[1])*M+S,2n*S),E=snap(e),P=snap(pi);
 for(const [I,a] of [[e,E],[pi,P]])ok(max(ab(a*S-I[0]*M),ab(a*S-I[1]*M))<S,"rounding check");
 return {H,s,h,mb,W,M,sb,S,e,pi,E,P,B:[[0n,0n,M],[W,0n,E],[0n,W,P]]};
}
function lin(k,U){return [0,1,2].map(i=>k[0]*U[0][i]+k[1]*U[1][i]+k[2]*U[2][i]);}
const tv=(u,p)=>dot(u,[p.M,p.E,p.P]);
const vec=(u,p)=>[p.W*u[1],p.W*u[2],tv(u,p)];
const canon=u=>u.find(z=>z!==0n)<0n?u.map(x=>-x):u;
const pos=u=>u.find(z=>z!==0n)>0n;
const inside=(u,H)=>u.every(x=>ab(x)<=H);
function interval([a,b,c],p){
 const mul=(I,z)=>z>=0n?[z*I[0],z*I[1]]:[z*I[1],z*I[0]],x=mul(p.e,b),y=mul(p.pi,c);
 const lo=a*p.S+x[0]+y[0],hi=a*p.S+x[1]+y[1];
 return {lo,hi,low:lo>0n?lo:hi<0n?-hi:0n,high:max(ab(lo),ab(hi))};
}
function checkBasis(p,V,U){
 ok(V.length===3&&U.length===3&&V.every(v=>v.length===3)&&U.every(u=>u.length===3),"matrix shape");
 ok(ab(det(U))===1n,"unimodularity");
 for(let i=0;i<3;i++)ok(same(V[i],vec(U[i],p)),"basis mismatch");
}
function cofactorBox(p,V,A){
 const upper=max(interval(A[0],p).high,interval(A[1],p).high);
 const C=A.map(u=>u.join(","));
 ok(A.length===2&&C[0]!==C[1]&&A.every(u=>u.length===3&&pos(u)&&inside(u,p.H)),"two distinct anchor classes");
 const T=upper*p.M/p.S+2n*p.H, J=p.W*p.H, den=ab(det(V));
 const dual=[cross(V[1],V[2]),cross(V[2],V[0]),cross(V[0],V[1])];
 const limits=dual.map(v=>(J*(ab(v[0])+ab(v[1]))+ab(v[2])*T)/den);
 const cuboid=limits.reduce((t,x)=>t*(2n*x+1n),1n);
 return {upper,T,limits,cuboid};
}
function certified(H,s,V,U,A,synthetic=null,cap=1000000n){
 const p=model(H,s,synthetic);checkBasis(p,V,U);
 const Q=cofactorBox(p,V,A),{limits,T,upper,cuboid}=Q;
 if(cuboid>cap)return {status:"cap_exceeded",limits,cuboid,mb:p.mb,sb:p.sb};
 const terms=[],[l,m,n]=limits;
 for(let i=-l;i<=l;i++)for(let j=-m;j<=m;j++)for(let k=-n;k<=n;k++){
   const u=lin([i,j,k],U);if(!pos(u)||!inside(u,H)||ab(tv(u,p))>T)continue;
   const L=interval(u,p);
   if(L.low>upper)continue; // any one passing this cannot be omitted later
   terms.push({u,...L});
 }
 terms.sort((a,b)=>a.low<b.low?-1:a.low>b.low?1:0);
 ok(terms.length>=2,"anchor loss");
 const first=terms[0],second=terms[1],clear=first.high<second.low&&second.high<=upper&&(terms.length===2||second.high<terms[2].low);
 return {status:clear?"certified":"needs_precision",mb:p.mb,sb:p.sb,S:p.S,cuboid,limits,coveredSignClasses:terms.length,
  upperNumerator:upper,first,second,thirdPresent:terms.length>2,thirdLower:terms.length>2?terms[2].low:null};
}
// Small cube only finds an upper cutoff. It is not used to prove completeness.
function anchors(p,U){
 let found=[];
 for(const z of [1n,2n,4n,8n]){
  found=[];
  for(let i=-z;i<=z;i++)for(let j=-z;j<=z;j++)for(let k=-z;k<=z;k++){
   const u=lin([i,j,k],U);if(pos(u)&&inside(u,p.H))found.push({u,hi:interval(u,p).high});
  }
  if(found.length>=2)break;
 }
 if(found.length<2)return [[1n,0n,0n],[0n,1n,0n]];
 found.sort((a,b)=>a.hi<b.hi?-1:a.hi>b.hi?1:0);
 return found.slice(0,2).map(x=>x.u);
}
function attempt(H,s,synthetic=null){
 const p=model(H,s,synthetic),{V,U,iterations,swaps}=reduce(p.B);
 const A=anchors(p,U),result=certified(H,s,V,U,A,synthetic);
 return {H,s,V,U,A,iterations,swaps,result};
}
function solve(H,synthetic=null){
 const passes=[];
 for(let s=40;s<=10240;s*=2){
  const a=attempt(H,s,synthetic);passes.push({s,status:a.result.status,cuboid:a.result.cuboid});
  if(a.result.status!=="needs_precision")return {passes,...a};
 }throw Error("precision cap");
}
function brute(H,s,synthetic){
 const p=model(H,s,synthetic),all=[];
 for(let a=-H;a<=H;a++)for(let b=-H;b<=H;b++)for(let c=-H;c<=H;c++){
  const u=[a,b,c];if(pos(u))all.push({u,...interval(u,p)});
 }
 all.sort((a,b)=>a.low<b.low?-1:a.low>b.low?1:0);
 ok(all[0].high<all[1].low&&all[1].high<all[2].low,"brute ties");
 return all.slice(0,2);
}
function selfTest(){
 const X=[];for(const H of [2n,3n,4n,5n,8n,10n,15n,24n]){
  const a=solve(H),b=brute(H,a.s,null);
  ok(a.result.status==="certified"&&same(b[0].u,a.result.first.u)&&same(b[1].u,a.result.second.u),"complete brute comparison");
  X.push({H,cuboid:a.result.cuboid});
 }
 const y=[];
 for(const sign of [1,-1]){
  const syn={N:130,sign},a=solve(2n,syn),b=brute(2n,a.s,syn);
  ok(a.result.status==="certified"&&a.passes.length>=2&&same(b[0].u,a.result.first.u)&&same(b[1].u,a.result.second.u),"adaptive near-tie");
  y.push({synthetic:true,N:syn.N,sign,passes:a.passes,first:a.result.first.u,second:a.result.second.u});
 }
 return {bruteActual:X,syntheticNearTie:y};
}
function packed(a){
 const r=a.result;
 const floorbits=(x,k)=>fl(x*10n**BigInt(k),r.S);
 const C=r.status==="certified"?{firstTimesH2:[floorbits(r.first.low*a.H*a.H,15),floorbits(r.first.high*a.H*a.H,15)+1n],secondTimesH2:[floorbits(r.second.low*a.H*a.H,15),floorbits(r.second.high*a.H*a.H,15)+1n],firstLeading:r.first.u.map(x=>String(x).slice(0,24)),secondLeading:r.second.u.map(x=>String(x).slice(0,24))}:null;
 return {status:r.status,HBits:bits(a.H),s:a.s,Mbits:r.mb,workBits:r.sb,iterations:a.iterations,swaps:a.swaps,cuboid:r.cuboid,limits:r.limits,coveredSignClasses:r.coveredSignClasses,normalizedTimes1e15:C,passes:a.passes};
}
function coords(u,U){
 const q=det(U);ok(ab(q)===1n,"coordinate lattice");
 return [cross(U[1],U[2]),cross(U[2],U[0]),cross(U[0],U[1])].map(v=>dot(u,v)/q);
}
function compact(a){
 const power=bits(a.H)-1,exactPower=a.H===(1n<<BigInt(power));
 return {...(exactPower?{heightPowerOfTwo:power}:{H:a.H}),s:a.s,U:a.U,
        anchorCoordinates:a.A.map(u=>coords(u,a.U)),summary:packed(a)};
}
function json(x){return JSON.stringify(x,(_,y)=>typeof y==="bigint"?y.toString():y,2)}
if(typeof process!=="undefined"){
 const opt=process.argv[2]??"--test";
 if(opt==="--test")console.log(json(selfTest()));
 else if(opt==="--verify"){
  const c=JSON.parse(require("node:fs").readFileSync(0,"utf8"));
  const H=c.heightPowerOfTwo!=null?1n<<BigInt(c.heightPowerOfTwo):BigInt(c.H),s=Number(c.s),U=c.U.map(a=>a.map(BigInt)),p=model(H,s);
  const V=U.map(u=>vec(u,p)),A=c.anchorCoordinates.map(k=>lin(k.map(BigInt),U));
  const a={H,s,V,U,A,result:certified(H,s,V,U,A)};console.log(json(process.argv[3]==="--summary"?packed(a):a.result));
 }else{
  const H=/^2\^[0-9]+$/.test(opt)?1n<<BigInt(opt.slice(2)):BigInt(opt);
  const a=solve(H);
  if(process.argv[3]==="--summary")console.log(json(packed(a)));
  else{
   // Certificate is the two anchors and unimodular coverage basis. Verifier recomputes every result.
   console.log(json(compact(a)));
  }
 }
}
