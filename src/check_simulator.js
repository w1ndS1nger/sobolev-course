// Tests use exactly the numerical code embedded in the offline HTML.
const fs=require('fs'),path=require('path'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync(path.join(__dirname,'../delivery/heart_simulator.html'),'utf8');
const core=html.match(/<script id="math-core">([\s\S]*?)<\/script>/)[1];
const context={};vm.createContext(context);vm.runInContext(core,context);const H=context.HeartMath;
const base={angle:240,digits:'1314',size:.25,thickness:.12,cx:0,cy:-.1,n:160};
const report={method:'Tests executed against exact embedded HTML numerical code',checks:[]};
for(let angle of[190,210,240,270,300,330]){let g=H.heart(angle),p=g.poly,A=0;for(let i=0;i<p.length;i++){let q=p[(i+1)%p.length];A+=p[i][0]*q[1]-p[i][1]*q[0];}assert(Math.abs(A/2-1)<5e-5);let k=p.findIndex(v=>Math.hypot(v[0]-g.top[0],v[1]-g.top[1])<1e-12),a=p[(k+p.length-1)%p.length].map((v,i)=>v-p[k][i]),b=p[(k+1)%p.length].map((v,i)=>v-p[k][i]),measured=360-Math.acos((a[0]*b[0]+a[1]*b[1])/Math.hypot(...a)/Math.hypot(...b))*180/Math.PI;assert(Math.abs(measured-angle)<1e-9);}
report.checks.push('Area normalization and true corner angle: 190,210,240,270,300,330 degrees');
let errors=[];for(let n of[60,120,240]){let mask=new Uint8Array((n+1)**2),h=1.8/n;for(let j=1;j<n;j++)for(let i=1;i<n;i++){let x=-.9+i*h,y=-.9+j*h;if(x*x+y*y<.7**2)mask[j*(n+1)+i]=1;}let sol=H.solve(mask,n),sum=0;for(let j=1;j<n;j++)for(let i=1;i<n;i++){let k=j*(n+1)+i,x=-.9+i*h,y=-.9+j*h;if(mask[k])sum+=(sol.u[k]-(.49-x*x-y*y)/4)**2*h*h;}errors.push({n,l2:Math.sqrt(sum),max:sol.maximum,residual:sol.residual});assert(sol.residual<2e-8);}assert(errors[2].l2<errors[1].l2&&errors[1].l2<errors[0].l2);report.disk=errors;
const a=H.compute(base),b=H.compute({...base,digits:'520'}),c=H.compute({...base,size:.30}),d=H.compute({...base,cx:.10}),e=H.compute({...base,angle:300}),none=H.compute({...base,digits:'none'});
for(let r of[a,b,c,d,e,none]){assert(r.dominanceViolation<1e-8);assert(r.current.integral<=r.baseline.integral+1e-8);assert(r.current.maximum>0);}
assert(Math.abs(c.current.integral-a.current.integral)>1e-5);assert(Math.abs(d.current.integral-a.current.integral)>1e-6);assert(Math.abs(e.current.integral-a.current.integral)>1e-5);assert(b.current.components>=2);assert.strictEqual(none.current.integral,none.baseline.integral);
assert.throws(()=>H.compute({...base,cx:.50,size:.4}),/边界/);assert.throws(()=>H.compute({...base,size:.1,thickness:.08,n:100}),/网格/);
report.checks.push('Dirichlet-hole pointwise dominance','Pattern, size, position, angle alter solution','Zero digit island preserved','No-hole identity','Outside holes rejected','Unresolved strokes rejected');
report.default={note:'Regression fixture at n=160; web UI default is n=300.',params:base,maximum:a.current.maximum,integral:a.current.integral,baselineMaximum:a.baseline.maximum,baselineIntegral:a.baseline.integral,residual:a.current.residual,components:a.current.components};
report.alternatives={digits520:{integral:b.current.integral,components:b.current.components},larger:{integral:c.current.integral},moved:{integral:d.current.integral},angle300:{integral:e.current.integral}};
const fine=H.compute({...base,n:480});
assert(fine.dominanceViolation<1e-8&&fine.current.residual<2e-8);
report.fine480={maximum:fine.current.maximum,integral:fine.current.integral,baselineMaximum:fine.baseline.maximum,baselineIntegral:fine.baseline.integral,residual:fine.current.residual};
// UI-state regression: reject stale results after an invalid parameter change.
// This is a DOM mock of the actual UI script, not a substitute for browser visual QA.
const elements={},workers=[];
function element(id){if(elements[id])return elements[id];const classes=new Set();return elements[id]={value:({angle:'240',digits:'1314',size:'.25',thickness:'.12',cx:'0',cy:'-.1',resolution:'300'})[id]||'',textContent:id==='math-core'?core:'',disabled:false,checked:false,classList:{add:x=>classes.add(x),remove:x=>classes.delete(x),contains:x=>classes.has(x)},events:{},addEventListener(name,fn){this.events[name]=fn;},getContext(){return new Proxy({createImageData:(w,h)=>({data:new Uint8ClampedArray(w*h*4)})},{get:(o,k)=>o[k]||(()=>{})});},getBoundingClientRect(){return{left:0,top:0,width:640,height:640};},setPointerCapture(){}};}
class MockWorker{constructor(){workers.push(this);}postMessage(){}terminate(){}}
const uiCtx={document:{getElementById:element,createElement:()=>element('generated-canvas')},Worker:MockWorker,URL:{createObjectURL:()=> 'blob:test',revokeObjectURL(){}},Blob:class{},setTimeout:()=>1,clearTimeout(){}};
vm.createContext(uiCtx);vm.runInContext(html.match(/<script id="ui-script">([\s\S]*?)<\/script>/)[1],uiCtx);
workers.at(-1).onmessage({data:{ok:true,result:a}});
assert.strictEqual(element('save-data').disabled,false);
element('cx').value='.5';element('cx').events.input();
assert.strictEqual(element('save-data').disabled,true);assert.strictEqual(element('max-value').textContent,'—');
element('compute').onclick();workers.at(-1).onmessage({data:{ok:false,error:'Invalid hole'}});
element('contours').checked=true;element('contours').onchange();
assert.strictEqual(element('save-data').disabled,true);assert(element('current-view').classList.contains('pending'));
assert.strictEqual(element('max-value').textContent,'—');
report.checks.push('UI stale-result regression: invalid input + contour toggle cannot restore old metrics or enable export');
const out=path.join(__dirname,'../experiments/results/simulator_validation');
fs.mkdirSync(out,{recursive:true});fs.writeFileSync(path.join(out,'checks.json'),JSON.stringify(report,null,2)+'\n');
console.log(JSON.stringify(report,null,2));
