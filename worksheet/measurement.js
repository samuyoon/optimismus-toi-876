/* TOI-876. These functions are used directly by the local worksheet.
   Inputs are the eight published, two-minute TESS SPOC light-curve files.
   This small reader only supports their particular FITS binary tables.
   Times are BJD_TDB - 2457000. Flux is in electrons per second.
   The test fixes timing supplied by the previous exploratory search.
   It never optimizes a period or selects a trial based on its depth. */
'use strict';
const schedules = {
  forecast: {p: 2.1427743692701045, t0: 2221.6043140635284},
  fit:      {p: 2.142776217232898, t0: 2221.6023473582213}
};
const seriesNames = ['TIME','CADENCENO','QUALITY','SAP_FLUX','PDCSAP_FLUX','SAP_BKG'];
const check = (condition, message) => { if (!condition) throw new Error(message); };
const average = a => a.length ? a.reduce((s,v)=>s+v,0)/a.length : NaN;
function headerAt(bytes, start) {
  const ascii = new TextDecoder('ascii'), h = Object.create(null);
  for (let i=start; i+80<=bytes.length; i+=80) {
    const card=ascii.decode(bytes.subarray(i,i+80)), key=card.slice(0,8).trim();
    if (key==='END') return {h, next:Math.ceil((i+80)/2880)*2880};
    if(card[8]!=='=') continue;
    const s=card.slice(10).trim();
    h[key]=s.startsWith("'")?s.slice(1,s.indexOf("'",1)).trim():s.split('/')[0].trim();
  }
  throw new Error('Could not find the end of the FITS header.');
}
// Full header plus data, including FITS block padding. Carry over every 32-bit overflow.
function fullChecksum(view, start, end) {
  let s=0;
  for(let i=start;i<end;i+=4){
    s+=view.getUint32(i,false);
    if(s>=4294967296) s-=4294967295;
  }
  return s===4294967295;
}
function readSPOC(bytes, sector) {
  const view=new DataView(bytes.buffer,bytes.byteOffset,bytes.byteLength);
  const primary=headerAt(bytes,0);
  check(+primary.h.NAXIS===0 && +primary.h.TICID===32497972 && +primary.h.SECTOR===sector,'Wrong target or sector.');
  const {h,next}=headerAt(bytes,primary.next);
  check(h.XTENSION==='BINTABLE' && h.EXTNAME==='LIGHTCURVE' && +h.TICID===32497972, 'Unexpected extension.');
  check(h.TIMESYS==='TDB' && h.TIMEUNIT==='d' && +h.BJDREFI===2457000 && +h.BJDREFF===0,'Unexpected time system.');
  const offset={}, format={}, size={D:8,E:4,J:4};
  let width=0;
  for(let i=1;i<=+h.TFIELDS;i++){
    const name=h['TTYPE'+i], kind=h['TFORM'+i];
    check(Object.hasOwn(size,kind) && !h['TZERO'+i] && !h['TSCAL'+i], 'Unsupported stored number type.');
    offset[name]=width; format[name]=kind; width+=size[kind];
  }
  const n=+h.NAXIS2, end=next+Math.ceil(n*width/2880)*2880;
  check(width===+h.NAXIS1 && +h.PCOUNT===0 && n>0 && end<=bytes.length,'Invalid table size.');
  check(seriesNames.every(k=>k in offset),'Missing observation column.');
  check(fullChecksum(view,0,primary.next) && fullChecksum(view,primary.next,end) &&
        fullChecksum(view,end,bytes.length),'The FITS checksum does not match.');
  const columns={};
  for(const name of seriesNames){
    const col=new Float64Array(n), type=format[name];
    for(let i=0;i<n;i++){
      const loc=next+i*width+offset[name];
      col[i]=type==='D'?view.getFloat64(loc,false):type==='E'?view.getFloat32(loc,false):view.getInt32(loc,false);
    }
    columns[name]=col;
  }
  return {sector,n,columns,version:primary.h.PROCVER, camera:+primary.h.CAMERA,ccd:+primary.h.CCD};
}
function sampleReason(c,i,maskExtra) {
  const t=c.TIME[i];
  if(!Number.isFinite(t)) return 'missing time';
  if(c.QUALITY[i]!==0) return 'quality flag';
  if(!Number.isFinite(c.SAP_FLUX[i]) || !Number.isFinite(c.PDCSAP_FLUX[i]) ||
     !(c.SAP_FLUX[i]>0 && c.PDCSAP_FLUX[i]>0)) return 'missing or nonpositive flux';
  if(!Number.isFinite(c.SAP_BKG[i])) return 'missing background';
  const old=t-1457.39545;
  if(Math.abs(old-Math.round(old/29.4829022)*29.4829022)<=0.15) return '29.48 d window';
  if(maskExtra && (Math.abs(t-1448.18)<=0.15 || Math.abs(t-2183.61)<=0.15)) return 'older isolated event';
  return '';
}
function interval(minute,plan){
  if(minute>=-plan.gap-60 && minute < -plan.gap) return 'before';
  if(minute>=-plan.half && minute<plan.half) return 'middle';
  if(minute>=plan.gap && minute<plan.gap+60) return 'after';
  return 'outside';
}
function measureWindow(obs, indices, center, plan) {
  const c=obs.columns;
  const rows=[], groups={before:[],middle:[],after:[]};
  for (const i of indices) {
    const m=(c.TIME[i]-center)*1440;
    if(m < -plan.gap-60 || m>=plan.gap+60) continue;
    const part=interval(m,plan);
    rows.push({i,m,part});
    if(part!=='outside') groups[part].push(i);
  }
  const counts=[groups.before.length,groups.middle.length,groups.after.length];
  const need=[30,plan.half,30].map(n=>Math.ceil(n*plan.percent/100));
  const usable=counts.every((n,j)=>n>=need[j]);
  function measure(column,sky=false) {
    const val=part=>average(groups[part].map(i=>c[column][i]));
    const before=val('before'), middle=val('middle'), after=val('after');
    const ref=(before+after)/2;
    return {before,middle,after,ref,depth:sky ? middle-ref : (1-middle/ref)*1e6};
  }
  return {center,counts,usable,rows,sap:measure('SAP_FLUX'),pdc:measure('PDCSAP_FLUX'),sky:measure('SAP_BKG',true)};
}
function observationsByCycle(obs,plan){
  const {t0,p}=schedules[plan.timing], c=obs.columns;
  // Each comparison includes all three windows from the very same cycle.
  // For the allowed shifts and widths they never overlap or cross a cycle boundary.
  check(plan.shift*p*1440>2*(plan.gap+60) && (0.5-plan.shift)*p*1440>plan.gap+60,
        'The windows would overlap or cross into another cycle.');
  const index=new Map();
  let minTime=Infinity,maxTime=-Infinity;
  for(let i=0;i<obs.n;i++){
    const t=c.TIME[i];
    if(Number.isFinite(t)){minTime=Math.min(t,minTime);maxTime=Math.max(t,maxTime);}
    if(sampleReason(c,i,plan.extra)) continue;
    const cycle=Math.round((t-t0)/p);
    if(!index.has(cycle)) index.set(cycle,[]);
    index.get(cycle).push(i);
  }
  const trials=[];
  for(let n=Math.ceil((minTime-t0)/p);n<=Math.floor((maxTime-t0)/p);n++){
    const center=t0+n*p, sample=index.get(n)||[];
    const windows=[0,-plan.shift,plan.shift].map(f=>measureWindow(obs,sample,center+f*p,plan));
    const ok=windows.every(w=>w.usable);
    function diff(field){
      return windows[0][field].depth-(windows[1][field].depth+windows[2][field].depth)/2;
    }
    trials.push({sector:obs.sector,n,windows,ok,
      sap:ok?diff('sap'):NaN, pdc:ok?diff('pdc'):NaN,
      sky:ok?Math.max(...windows.map(w=>Math.abs(w.sky.depth))):NaN});
  }
  return trials;
}
function summarize(cycles,field) {
  const keep=cycles.filter(x=>x.ok);
  const depths=[0,1,2].map(j=>average(keep.map(t=>t.windows[j][field].depth)));
  return {n:keep.length,depths,delta:average(keep.map(t=>t[field])),
          positive:keep.filter(t=>t[field]>0).length};
}
// The plots show the average flux in a 10-minute bin per window, then per sector.
// Depth calculations above always use the two-minute samples directly.
function profile(cycles,obs,j,plan){
  const range=plan.gap+60, bins=Array.from({length:range/5},()=>[]);
  const col=obs.columns[plan.flux==='sap'?'SAP_FLUX':'PDCSAP_FLUX'];
  for(const t of cycles.filter(z=>z.ok)){
    const w=t.windows[j], ref=w[plan.flux].ref, per=bins.map(()=>[]);
    for(const {m,i} of w.rows){
      const k=Math.floor((m+range)/10);
      if(k>=0 && k<per.length) per[k].push(1e6*(col[i]/ref-1));
    }
    per.forEach((a,k)=>{ if(a.length) bins[k].push(average(a)); });
  }
  return bins.map((a,k)=>({m:10*k+5-range,y:average(a),n:a.length}));
}
