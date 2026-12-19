const $=id=>document.getElementById(id),element=(tag,value)=>{const e=document.createElement(tag);if(value!==undefined)e.textContent=value;return e;};
const snapshots=[],source=JSON.parse($('snapshots').textContent),rowViews=new Map();let current,selectedRow;
for(const item of source){try{snapshots.push(normalize(item.data,item.label));}catch(error){$('load-status').textContent=`Skipped ${item.label}: ${error.message}`;}}
const option=(select,value,label)=>{const o=element('option',label);o.value=value;select.append(o);};
const filters=['implementation','operation','size','problem','ordering'];
function fillFilters(rows){
 for(const key of filters){
  const select=$(key),previous=select.options.length?select.value:'*';
  const values=[...new Set(rows.map(row=>row[key]??''))];
  const available=values.some(value=>value!=='');
  if(key==='problem'||key==='ordering')$(key+'-filter').hidden=!available;
  select.replaceChildren();
  option(select,'*','All');
  if(!available)continue;
  values.sort((a,b)=>key==='size'?a-b:a.localeCompare(b));
  for(const value of values)option(select,String(value),value===''?'Unspecified':value);
  if([...select.options].some(o=>o.value===previous))select.value=previous;
 }
}
function workloadLabel(row){
 return [`${row.operation} / ${row.size}`,row.problem,row.ordering&&`${row.ordering} ordering`].filter(Boolean).join(' · ');
}
function fillSnapshots(){for(const side of ['baseline','candidate']){const previous=$(side).value;$(side).replaceChildren();snapshots.forEach((s,i)=>option($(side),i,`${s.label} · ${s.revision?.slice(0,8)||'unknown revision'} · ${s.created_at.slice(0,10)}`));if(previous)$(side).value=previous;}}
const timing=v=>v>=1e6?(v/1e6).toFixed(3)+' ms':v>=1e3?(v/1e3).toFixed(2)+' µs':v.toFixed(2)+' ns';
function snapshotIdentity(side,snapshot){const reference=`${snapshot.created_at.slice(0,10)||'Undated'} · ${snapshot.revision?.slice(0,8)||'unknown revision'}${snapshot.dirty?' · dirty':''}`;for(const prefix of ['', 'sample-']){$(prefix+side+'-label').textContent=snapshot.label;$(prefix+side+'-label').title=snapshot.label;$(prefix+side+'-reference').textContent=reference;}}
function inspect(row,{navigate=false}={}){selectedRow=row;for(const [r,{tr,button}] of rowViews){tr.className=r===row?'selected':'';button.setAttribute('aria-pressed',String(r===row));}const view=rowViews.get(row);$('sample-back').href=view?'#'+view.button.id:'#results';const b=row.before?.samples||[],c=row.after?.samples||[];$('sample-title').textContent=`${row.implementation} / ${workloadLabel(row)} · baseline ${b.length}, candidate ${c.length} batches`;
 $('sample-values').textContent=`Baseline ns/op: ${b.map(s=>s.ns_per_op.toPrecision(7)).join(', ')||'not recorded'}\nCandidate ns/op: ${c.map(s=>s.ns_per_op.toPrecision(7)).join(', ')||'not recorded'}`;
 const canvas=$('sample-chart'),ctx=canvas.getContext('2d'),w=canvas.clientWidth,dpr=Math.min(2,devicePixelRatio||1),h=180;canvas.width=w*dpr;canvas.height=h*dpr;ctx.setTransform(dpr,0,0,dpr,0,0);ctx.clearRect(0,0,w,h);
 const style=getComputedStyle(document.documentElement),ink=style.getPropertyValue('--muted').trim(),max=Math.max(1,...b.map(s=>s.ns_per_op),...c.map(s=>s.ns_per_op))*1.05;
 ctx.fillStyle=ink;ctx.font='13px system-ui';ctx.fillText('0',15,170);ctx.fillText(timing(max),Math.max(20,w-110),170);
 [b,c].forEach((samples,j)=>{const y=55+j*60;ctx.fillStyle=ink;ctx.fillText(j?'Candidate':'Baseline',15,y-20);ctx.strokeStyle=ink;ctx.beginPath();ctx.moveTo(15,y);ctx.lineTo(w-15,y);ctx.stroke();ctx.fillStyle=style.getPropertyValue(j?'--orange':'--green').trim();samples.forEach((s,i)=>{ctx.beginPath();ctx.arc(15+(w-30)*s.ns_per_op/max,y+(i%3-1)*5,4,0,Math.PI*2);ctx.fill();});});
 if(navigate&&matchMedia('(max-width: 1050px)').matches){$('sample-heading').focus({preventScroll:true});$('sample-panel').scrollIntoView({block:'start'});}
}
function clearInspection(){selectedRow=null;$('sample-title').textContent='No workloads match these filters.';$('sample-values').textContent='';$('sample-back').href='#results';const canvas=$('sample-chart');canvas.getContext('2d').clearRect(0,0,canvas.width,canvas.height);}
function renderRows(){if(!current)return;const filtered=current.rows.filter(r=>filters.every(k=>$(k).value==='*'||String(r[k]??'')===$(k).value)&&($('visibility').value==='all'||r.ratio!==null));
 filtered.sort($('sort').value==='change'?(a,b)=>(b.change??-Infinity)-(a.change??-Infinity):(a,b)=>
  a.implementation.localeCompare(b.implementation)||a.operation.localeCompare(b.operation)||a.size-b.size||
  (a.problem??'').localeCompare(b.problem??'')||(a.ordering??'').localeCompare(b.ordering??''));
 $('rows').replaceChildren();rowViews.clear();for(const [i,r] of filtered.entries()){const tr=element('tr'),identity=element('td'),button=element('button',workloadLabel(r));button.id=`comparison-workload-${i}`;button.setAttribute('aria-label',`Inspect ${r.implementation} ${workloadLabel(r)}`);button.setAttribute('aria-controls','sample-panel');button.onclick=()=>inspect(r,{navigate:true});identity.append(button,element('small',r.implementation));tr.append(identity);rowViews.set(r,{tr,button});
 for(const side of ['before','after']){const row=r[side];tr.append(element('td',row?.median?timing(row.median):row?.status||'missing'));}
 const change=element('td',r.ratio===null?'—':`${r.ratio.toFixed(3)}×`);if(r.change!==null){change.className=r.change>0?'slower':'faster';change.append(element('small',`${r.change>=0?'+':''}${r.change.toFixed(1)}%`));}
 const evidence=element('td'),details=element('details'),summary=element('summary',`${r.state}${r.warnings.length?' · '+r.warnings.length+' caveat'+(r.warnings.length===1?'':'s'):''}`);details.append(summary,element('p',`Batches: baseline ${r.before?.samples.length??'—'} / candidate ${r.after?.samples.length??'—'}.`));
 for(const [side,label] of [['before','Baseline'],['after','Candidate']])if(r[side]?.median)details.append(element('p',`${label} MAD: ${timing(r[side].mad)}.`));
 details.append(element('p',r.envelope?`Observed range envelope: ${r.envelope.map(v=>v.toFixed(3)+'×').join(' … ')}. Not a confidence interval.`:'No comparable range envelope.'));
 if(r.warnings.length){const warnings=element('ul');warnings.append(...r.warnings.map(w=>element('li',w)));details.append(warnings);}evidence.append(details);tr.append(change,evidence);$('rows').append(tr);}
 const matched=current.rows.filter(r=>r.ratio!==null).length;$('counts').textContent=`${filtered.length} visible / ${current.rows.length} total rows · ${matched} comparable · ${current.rows.length-matched} missing, failed or incompatible.`;
 if(filtered.length)inspect(filtered.includes(selectedRow)?selectedRow:filtered[0]);else clearInspection();
}
function update(){const base=snapshots[Number($('baseline').value)],candidate=snapshots[Number($('candidate').value)];if(!base||!candidate){$('load-status').textContent='Load two valid snapshots to compare.';$('download').disabled=true;return;}
 current=compare(base,candidate);$('download').disabled=false;
 for(const [side,s] of [['baseline',base],['candidate',candidate]]){snapshotIdentity(side,s);$(side+'-meta').textContent=JSON.stringify({recorded_revision:s.revision,dirty:s.dirty,source_sha256:s.source_sha256,created_at:s.created_at,suite:s.suite,seed:s.seed,machine:s.machine,methodology:s.methodology,toolchains:s.implementations.map(i=>({implementation:i.id,version:i.toolchain}))},null,2);}
 $('blocked').textContent=current.blocked.length?'Ratios withheld: '+current.blocked.join(' '):'No explicit metadata mismatch blocks ratios. Review the caveats below.';$('warnings').replaceChildren(...current.warnings.map(w=>element('li',w)));
 fillFilters(current.rows);
 renderRows();
}
fillSnapshots();$('baseline').value=String(Math.max(0,snapshots.findIndex(s=>s.label.startsWith('latest'))));const baselineIndex=Number($('baseline').value);let preferred=baselineIndex===0?1:0,best=-1;for(let i=0;i<snapshots.length;i++){if(i===baselineIndex)continue;const count=compare(snapshots[baselineIndex],snapshots[i]).rows.filter(r=>r.ratio!==null).length;if(count>best){preferred=i;best=count;}}$('candidate').value=String(Math.max(0,preferred));
for(const side of ['baseline','candidate']){$(side).onchange=update;$(side+'-file').onchange=async event=>{const file=event.target.files[0];if(!file)return;try{if(file.size>20*1024*1024)throw new Error('Maximum file size is 20 MiB.');const added=normalize(JSON.parse(await file.text()),file.name);snapshots.push(added);fillSnapshots();$(side).value=String(snapshots.length-1);$('load-status').textContent=`Loaded ${file.name} locally.`;update();}catch(error){$('load-status').textContent=`File rejected: ${error.message}`;}event.target.value='';};}
for(const key of [...filters,'visibility','sort'])$(key).onchange=renderRows;
$('swap').onclick=()=>{const v=$('baseline').value;$('baseline').value=$('candidate').value;$('candidate').value=v;update();};
$('download').onclick=()=>{if(!current)return;const data=exportComparison(snapshots[Number($('baseline').value)],snapshots[Number($('candidate').value)],current),url=URL.createObjectURL(new Blob([JSON.stringify(data,null,2)],{type:'application/json'})),a=element('a');a.href=url;a.download='comparison.json';a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);};
for(const event of ['resize','matrix-theme-change'])addEventListener(event,()=>{if(selectedRow)inspect(selectedRow);});update();
