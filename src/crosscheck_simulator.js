// Cross-method comparisons, using the exact offline HTML core and FEM summaries.
const fs=require('fs'),path=require('path'),vm=require('vm'),assert=require('assert');
const root=path.resolve(__dirname,'..');
const html=fs.readFileSync(path.join(root,'delivery/heart_simulator.html'),'utf8');
const ctx={};vm.createContext(ctx);vm.runInContext(html.match(/<script id="math-core">([\s\S]*?)<\/script>/)[1],ctx);
const data=JSON.parse(fs.readFileSync(path.join(root,'experiments/results/research/metrics.json'),'utf8'));
const comparisons=[];
for(const digits of['none','1314','520']){
 const id='a240_'+digits;
 const refs=data.convergence.filter(c=>c.id===id).sort((a,b)=>a.max_triangle_area-b.max_triangle_area);
 const reference=refs[0]||data.cases.find(c=>c.id===id),fem=reference.metrics;
 for(const n of[160,300,480]){
  const r=ctx.HeartMath.compute({angle:240,digits,size:.25,thickness:.12,cx:0,cy:-.1,n});
  assert(r.current.residual<2e-8);assert(r.dominanceViolation<1e-8);
  comparisons.push({case:id,N:n,fd_max:r.current.maximum,fem_max:fem.max,fd_T:r.current.integral,fem_T:fem.T,
    relative_T_difference:(r.current.integral-fem.T)/fem.T,relative_M_difference:(r.current.maximum-fem.max)/fem.max,
    fem_max_triangle_area:reference.max_triangle_area||data.config.max_triangle_area,fd_components:r.current.components,fem_components:fem.components,
    fd_relative_algebraic_residual:r.current.residual,stroke_cells:r.strokeCells});
 }
}
const out=path.join(root,'experiments/results/web_validation');fs.mkdirSync(out,{recursive:true});
const report={interpretation:'FD versus finite FEM reference, not exact error. FD staircase geometry and nodal area/integral approximations differ from conforming FEM. Same continuous heart and seven-segment strokes; verify resolution sensitivity.',comparisons};
fs.writeFileSync(path.join(out,'crosscheck.json'),JSON.stringify(report,null,2)+'\n');console.log(JSON.stringify(report,null,2));
