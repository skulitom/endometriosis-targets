"use strict";
(() => {
  const by = id => document.getElementById(id);
  const D = JSON.parse(by("data").textContent);
  const teal = "#006761", rust = "#984325";
  const fixed = (n, digits=3) => Number(n).toFixed(digits);
  const fold = (v, digits=3) => v === null ? "Unavailable" : fixed(v,digits)+"×";
  const pct = x => fixed(x*100,1)+"%";
  function el(tag, value="", parent) {
    const e = document.createElement(tag);
    if(value !== "") e.textContent = value;
    if(parent) parent.append(e);
    return e;
  }
  function options(id, pairs) {
    for (const [v,label] of pairs) el("option",label,by(id)).value=v;
  }
  function rows(target, entries) {
    const tbody = document.querySelector("#"+target+" tbody");
    tbody.replaceChildren();
    for(const row of entries) {
      const tr=el("tr","",tbody);
      row.forEach((cell,j) => {
        const main=el(j===0 ? "th":"td","",tr);
        if(j===0) main.scope="row";
        if(Array.isArray(cell)){
          main.textContent=cell[0];
          if(cell[1]) el("span",cell[1],main);
        } else main.textContent=cell;
      });
    }
  }
  function svg(tag, attrs, parent, value="") {
    const e = document.createElementNS("http://www.w3.org/2000/svg",tag);
    for (const [k,v] of Object.entries(attrs)) e.setAttribute(k,v);
    if(value) e.textContent=value;
    parent.append(e);
    return e;
  }
  function chart(id,h,label){
    const host=by(id), w=Math.max(230,Math.floor(host.getBoundingClientRect().width));
    host.replaceChildren();
    const root=svg("svg",{viewBox:"0 0 "+w+" "+h, width:w, height:h,
      role:"img","aria-label":label,preserveAspectRatio:"xMidYMid meet"},host);
    const line=(x1,y1,x2,y2,cls="rule",extra={})=>svg("line",{x1,y1,x2,y2,class:cls,...extra},root);
    const text=(x,y,s,cls="axis",anchor="middle")=>svg("text",{x,y,class:cls,"text-anchor":anchor},root,s);
    return {root,w,line,text};
  }
  function highlight(id,value){
    by(id).setAttribute("aria-pressed",String(value));
  }
  function strong(parent,copy){
    el("strong",copy,parent);
  }
  let denominator="stage";
  options("timed-gene",Object.keys(D.organoid).map(k=>[k,k]));
  function timed(){
    const gene=by("timed-gene").value, d=D.organoid[gene], a=d[denominator];
    const isPre=denominator==="stage", isEarly=denominator==="early";
    highlight("prior",isPre);highlight("earlier",isEarly);highlight("parallel",denominator==="parallel");
    const yMax=isPre ? 1.5 : isEarly ? 3 : 4;
    const {root,w,text,line}=chart("stage-plot",232,gene+" RNA relative to "+
      (isPre ? "the stage before hormone withdrawal":isEarly ? "the stage before differentiation":"parallel no-hormone cultures")+
      ". Before withdrawal, 24 hours, 48 hours. "+a.map(v=>fold(v)).join(", "));
    const base=201, x0=w<340 ? 34:42, width=w-x0-3, step=width/3;
    const y=v=> base-173*v/yMax;
    [0,...(isPre ? [.5,1,1.5] : isEarly ? [1,2,3] : [1,2,3,4])].forEach(v=>{
      line(x0,y(v),w-2,y(v),v===1?"base":"rule");
      text(x0-8,y(v)+4,String(v)+"×","axis","end");
    });
    a.forEach((v,j)=>{
      const x=x0+step*(j+.5), wid=Math.min(72,step*.54);
      if(v===null){
        text(x,122,"No data","label");
      } else {
        svg("rect",{x:x-wid/2,y:y(v),width:wid,height:base-y(v),rx:3,fill:j===0?"#5b797a":teal},root);
        text(x,y(v)-9,fold(v,w<340?2:3),"data-label");
      }
      text(x,222,["Before","24 h","48 h"][j],"label");
    });
    const msg=by("timed-facts");
    msg.replaceChildren();
    strong(msg,gene+" · "+d.name+". ");
    if(isPre){
      msg.append("At 48 hours, the fitted RNA level was "+fold(a[2])+" the pre-withdrawal level. ");
      msg.append("Select parallel cultures to compare groups at the same stage.");
    }else if(isEarly){
      msg.append("At 48 hours, the fitted RNA level was "+fold(a[2])+" the level before differentiation. The comparison includes the intervening hormone response.");
    }else{
      msg.append("The ratio to no-hormone cultures went from "+fold(a[0])+" to "+fold(a[2])+". The ratio of changes was "+fold(d.change)+".");
    }
    by("timed-foot").textContent=isPre ?
      "Each bar uses the pre-withdrawal stage as 1. The source tests each stage against the other six combined. No pairwise uncertainty was available." :
      isEarly ? "The reference precedes the three bars. The first bar is the stage immediately before hormone withdrawal. The source has no direct tests of these reconstructed ratios." :
      "The 48 h change relative to the parallel change has an adjusted p value of "+d.q.toPrecision(3)+". There is no separate test for the final level. A 24 h parallel contrast was unavailable.";
    rows("time-table",Object.entries(D.organoid).map(([k,r])=>[k,...r[denominator].map(v=>fold(v))]));
  }
  options("study",Object.entries(D.studies).map(([k,v])=>[k,v.title]));
  function logarithmic(id,title,data,minPower,maxPower,ticks){
    const h=35+data.length*67;
    const {root,w,line,text}=chart(id,h,title+". The table below gives every plotted estimate.");
    const x=v=> 16+(w-32)*(Math.log2(v)-minPower)/(maxPower-minPower);
    const startY=6, endY=h-26;
    for (const tick of ticks){
      line(x(tick),startY,x(tick),endY,tick===1?"base":"rule");
      text(x(tick),endY+18,(tick===.0625?"1/16":tick===.25?"¼":tick===.5?"½":tick)+"×");
    }
    data.forEach((d,j)=>{
      const top=startY+67*j;
      const backWidth=Math.min(w,d.label.length*7.8+10);
      svg("rect",{x:0,y:top,width:backWidth,height:18,fill:"white"},root);
      text(2,top+12,d.label,"label","start");
      d.points.forEach((pt,i)=>{
        const cy=top+(d.points.length===1?39:31+i*18);
        const color=i===0?teal:rust;
        if(pt.range){
          line(x(pt.range[0]),cy,x(pt.range[1]),cy,"",{"stroke":color,"stroke-width":2.5});
          for (const v of pt.range) line(x(v),cy-4,x(v),cy+4,"",{stroke:color,"stroke-width":1.7});
        }else {
          line(x(1),cy,x(pt.v),cy,"",{stroke:color,"stroke-width":3});
        }
        if(i===0) svg("circle",{cx:x(pt.v),cy,r:5.4,fill:color},root);
        else svg("rect",{x:x(pt.v)-5,y:cy-5,width:10,height:10,fill:color},root);
      });
    });
  }
  options("signal-ref",Object.entries(D.donors.refs));
  options("signal-gene",Object.keys(D.donors.genes).map(k=>[k,k]));
  function signals(){
    const site=by("signal-site").value, ref=by("signal-ref").value, g=by("signal-gene").value;
    const d=D.donors.sites[site][ref][g], groups=["Stromal","Epithelial"];
    const measures=[["Fraction detected","detection_ratio"],["Signal per detection","per_detection_ratio"],["Mean signal","mean_ratio"]];
    const points=measures.map(([label,k])=>({label,points:groups.map(c=>({v:d[c][k]}))}));
    const title=g+" in "+(site==="EcP"?"peritoneal":"ovarian")+" lesions vs "+D.donors.refs[ref].toLowerCase();
    by("signal-caption").textContent=title;
    by("signal-kind").textContent=g+" · "+D.donors.genes[g]+". Multiply the first two ratios in each class to get its mean signal ratio, before rounding.";
    logarithmic("signal-plot",title,points,-2,2,[.25,.5,1,2,4]);
    rows("signal-table",measures.map(([label,k])=>[label,...groups.map(c=>fold(d[c][k]))]));
    const fmt=x=>x.map(n=>n.toLocaleString("en-US")).join(" of ");
    by("signal-counts").textContent="Cells with detectable RNA in lesion vs reference. "+groups.map(c=>c+" "+fmt(d[c].test_count)+" vs "+fmt(d[c].reference_count)+".").join(" ");
    by("signal-limit").textContent=(site==="EcO"?"Only 30 epithelial cells came from ovarian lesions. ":"")+(ref==="Ctrl"?"Three people contributed control lining. ":ref==="EuE"?"These pooled ratios mix contributors with different cell counts. ":"Nearby peritoneum is a disease-associated reference. ")+"Sequencing depth can affect the signal. RNA does not measure glutathione production or recovery.";
  }
  function tissue(){
    const key=by("study").value, v=D.studies[key], wide=key==="RNA";
    by("study-desc").textContent=v.description;
    by("study-note").textContent=v.note;
    by("study-link").href=v.link;
    const points=v.rows.map(r=>({label:r.label,points:["GCLC","GCLM"].map((g,j)=>({v:r[g],range:r.bands?r.bands[j]:null}))}));
    logarithmic("forest",v.title,points,wide?-4:-2,2,wide?[.0625,.25,1,4]:[.25,.5,1,2,4]);
    const box=by("study-rows");
    box.replaceChildren();
    const tab=el("table","",box);
    tab.id="tissue-table";
    el("caption",key==="lining"?"Estimates and pointwise 95% intervals":v.rows[0].bands?"Estimates and sensitivity ranges":"Estimates relative to this study’s reference",tab);
    const tr=el("tr","",el("thead","",tab));
    ["Comparison","GCLC","GCLM"].forEach(k=>el("th",k,tr).scope="col");
    el("tbody","",tab);
    rows("tissue-table",v.rows.map(r=>[[r.label,r.n],...["GCLC","GCLM"].map((g,j)=>[
      fold(r[g]),r.bands?r.bands[j].map(s=>fixed(s,2)).join("–"):""
    ])]));
  }
  options("state",Object.keys(D.states).map(k=>[k,k]));
  function states(){
    const current=by("state").value, data=D.states[current];
    const {w,line,text,root}=chart("state-plot",307,current+" as a share of captured cells. Donor ranges and estimates in the table below.");
    const max=Math.max(...data.map(x=>x.approx_max_of_three_percent));
    const top=[1,2,5,10,20,40,60,80,100].find(v=>max<=v);
    const x=v=>17+(w-38)*v/top;
    for(const v of [0,top/2,top]){
      line(x(v),23,x(v),303,"rule");
      text(x(v),13,v+"%");
    }
    const point=v=>fixed(v,v>=10?1:2)+"%";
    const arr=[];
    data.forEach((d,i)=>{
      const cy=43+i*47;
      const v=d.approx_pooled_percent,lo=d.approx_min_of_three_percent,hi=d.approx_max_of_three_percent;
      const stage=d.stage.replace("Horm Withdr","Withdrawal").replace("E2-diff","Estradiol").replace(/(\d+)h$/, "$1 h");
      svg("rect",{x:0,y:cy-14,width:w,height:18,fill:"white"},root);
      text(1,cy,stage,"label","start");
      text(w-2,cy,point(v),"label","end");
      line(x(lo),cy+16,x(hi),cy+16,"",{stroke:"#6e9998","stroke-width":3});
      for(const u of [lo,hi])line(x(u),cy+12,x(u),cy+20,"",{stroke:"#6e9998","stroke-width":2});
      svg("circle",{cx:x(v),cy:cy+16,r:5,fill:teal},root);
      arr.push([stage,point(v),fixed(lo,2)+"–"+fixed(hi,2)+"%"]);
    });
    rows("state-table",arr);
  }
  let groupWeight=true;
  function pool(){
    highlight("lineage",groupWeight);highlight("pair",!groupWeight);
    const d=D.pool, k=groupWeight?"equal_lineage_fraction":"pair_weighted_fraction";
    const {w,line,text,root}=chart("pool-plot",194,"Fraction with lower GSH, weighted by "+(groupWeight?"cancer lineage":"cell-line pair")+". "+d.rows.map(z=>z.name+" "+pct(z[k])).join(". "));
    const x=v=>16+(w-36)*v;
    for(const v of [0,.25,.5,.75,1]){
      line(x(v),23,x(v),189,v===.5?"base":"rule");
      text(x(v),13,(100*v)+"%");
    }
    const arr=[];
    d.rows.forEach((r,i)=>{
      const y=44+i*56;
      svg("rect",{x:0,y:y-14,width:w,height:18,fill:"white"},root);
      text(1,y,r.name,"label","start");
      text(w-1,y,pct(r[k]),"label","end");
      line(x(0),y+17,x(r[k]),y+17,"",{stroke:i?"#638584":teal,"stroke-width":7});
      line(x(.5),y+9,x(.5),y+25,"base");
      svg("circle",{cx:x(r[k]),cy:y+17,r:5,fill:i?"#345c61":teal},root);
      arr.push([r.name,r.pairs.toLocaleString("en-US"),pct(r[k])]);
    });
    rows("pool-table",arr);
    const r=d.rows[0], out=by("pool-facts");
    out.replaceChildren();
    strong(out,"Opposing directions · "+pct(r[k])+". ");
    out.append(groupWeight ? "The 95% range from resampling cancer lineages was "+d.range.map(pct).join(" to ")+". Each lineage counts once." :
      "GSH was lower in "+r.lower.toLocaleString("en-US")+" of "+r.pairs.toLocaleString("en-US")+" comparisons. Lineages with more pairs count more.");
    out.append(" A model trained on other lineages ordered "+pct(d.model[k])+" of these pairs correctly under this weighting.");
  }
  function mixing(use="current"){
    const site=by("site").value, m=D.mixing[site][by("mix-gene").value];
    const e=m.Epithelial,s=m.Stromal;
    const ref=e.reference_cells/(e.reference_cells+s.reference_cells);
    const test=e.test_cells/(e.test_cells+s.test_cells);
    if(use==="reference" || use==="test") by("ep-share").value=(use==="reference"?ref:test)*100;
    const frac=Number(by("ep-share").value)/100;
    const value=(frac*e.test_value+(1-frac)*s.test_value)/(frac*e.reference_value+(1-frac)*s.reference_value);
    const bars=by("composition-bars");
    bars.replaceChildren();
    for(const [label,f] of [["Control lining",ref],["Lesion",test],["Common mix",frac]]){
      const head=el("div","",bars);
      head.className="band-label";
      el("span",label,head);
      el("span",pct(f)+" epithelial",head);
      const b=el("div","",bars);
      b.className="band";
      b.setAttribute("aria-hidden","true");
      el("i","",b).style.width=(100*f)+"%";
    }
    by("cell-count").textContent="Lesion samples include "+e.test_cells.toLocaleString("en-US")+" epithelial and "+
      s.test_cells.toLocaleString("en-US")+" stromal cells."+(site==="EcO"?" Giving this small epithelial group much more weight makes that estimate particularly fragile.":"");
    by("as-is").textContent=fold(m.observed_ratio);
    by("as-if").textContent=fold(value);
    by("percent").textContent=pct(frac);
    by("ep-share").setAttribute("aria-valuetext",pct(frac)+" epithelial");
  }
  function fluid(){
    const names=["Reported signal","Median-ratio scaling","Total scaling"];
    logarithmic("fluid-plot","Ovarian fluid signal and 95% ranges",D.fluid.map((r,j)=>({
      label:names[j],points:[{v:r.geometric_ratio,range:[r.welch_low,r.welch_high]}]
    })),-2,2,[.25,.5,1,2,4]);
    rows("fluid-table",D.fluid.map((r,j)=>[names[j],fold(r.geometric_ratio),fixed(r.welch_low,2)+"–"+fixed(r.welch_high,2)]));
  }
  let showFraction=true;
  function simulate(){
    const v=+by("supply").value,k=+by("turnover").value;
    by("rate").textContent=fixed(v,2);
    by("loss").textContent=fixed(k,2);
    highlight("fraction",showFraction);highlight("amount",!showFraction);
    const T=4, hMax=showFraction?1:Math.ceil(2*Math.max(1,v/k))/2;
    const {root,w,text,line}=chart("simulation",238,showFraction?
        "Artificial recovery fraction versus arbitrary time.":"Artificial pool amount versus arbitrary time.");
    const x=t=>41+(w-58)*t/T,y=p=>190-173*p/hMax;
    const amount=(t,a,b)=>a/b*(1-.6*Math.exp(-b*t));
    const quantity=(t,a,b)=>showFraction?1-Math.exp(-b*t):amount(t,a,b);
    for(let j=0;j<=4;j++){
      const r=j*hMax/4;
      line(x(0),y(r),x(T),y(r),"rule");
      text(x(0)-7,y(r)+4,showFraction?pct(r).replace(".0%","%"):String(+fixed(r,2)),"axis","end");
      text(x(j),209,String(j));
    }
    text(w/2,232,"Time in arbitrary units");
    for (const [a,b,col,dash] of [[v,k,teal,false],[1,1,rust,true]]){
      const pts=Array.from({length:161},(_,i)=>[x(T*i/160),y(quantity(T*i/160,a,b))].join(",")).join(" ");
      svg("polyline",{points:pts,stroke:col,"stroke-width":dash?2.5:3.5,"stroke-dasharray":dash?"7 6":"none",fill:"none"},root);
      const t=Math.LN2/b;
      if(showFraction) svg("circle",{cx:x(t),cy:y(.5),r:dash?4:6,fill:col},root);
    }
    const msg=by("sim-note");
    msg.replaceChildren();
    strong(msg,k===1 ? "Both pools close half their starting gap in "+fixed(Math.LN2)+" time units. " : "Closing half the starting gap takes "+fixed(Math.LN2/k)+" time units in the example and "+fixed(Math.LN2)+" in the reference. ");
    msg.append(k===1 ? "The fractional curves coincide. At equal turnover, changing supply changes the pool size and absolute gain." :
        "The example closes its own starting gap "+(k>1?"faster":"more slowly")+" because its turnover differs.");
    const show=(title,a,b)=>[title,fixed(a),fixed(b)];
    rows("simulation-table",[
      show("Prior level",1,v/k),show("At removal",.4,.4*v/k),
      show("Initial net gain per time",.6,.6*v),show("Half-return time",Math.LN2,Math.LN2/k),
      show("Amount at time 1",amount(1,1,1),amount(1,v,k)),
      ["Gap closed at time 1",pct(1-Math.exp(-1)),pct(1-Math.exp(-k))]
    ]);
  }
  const profiles=D.profiles;
  let includeModifier=false;
  options("balance-ref",Object.entries(profiles.comparisons).map(([key,d])=>[key,d.title]));
  function ratioPlot(id,heading,items,power,ticks){
    const {w,line,text,root}=chart(id,40+items.length*56,heading+". "+
      items.map(v=>v.name+" "+fold(v.point)+(v.extent?", "+fixed(v.extent[0])+" to "+fixed(v.extent[1]):"")).join(". "));
    const x=v=>22+(w-44)*(Math.log2(v)-power[0])/(power[1]-power[0]);
    for(const [mark,label] of ticks){
      line(x(mark),21,x(mark),32+items.length*56,mark===1?"base":"rule");
      text(x(mark),13,label+"×");
    }
    const body=[];
    items.forEach((v,i)=>{
      const y=42+i*56;
      svg("rect",{x:0,y:y-14,width:w,height:18,fill:"white"},root);
      text(1,y,v.name,"label","start");
      text(w-1,y,fold(v.point),"label","end");
      const paint=v.tint||teal;
      const range=v.extent;
      if(range){
        const lo=x(range[0]), hi=x(range[1]);
        line(lo,y+22,hi,y+22,"",{stroke:paint,"stroke-width":2.6});
        for(const end of [lo,hi])line(end,y+17,end,y+27,"",{stroke:paint,"stroke-width":1.6});
      }
      svg("circle",{cx:x(v.point),cy:y+22,r:5,fill:paint,stroke:"white","stroke-width":1.3},root);
      body.push([v.name,fold(v.point),range?fixed(range[0])+"–"+fixed(range[1]):"Unavailable"]);
    });
    return body;
  }
  function balance(){
    const group=by("balance-ref").value, paired=group==="paired";
    const key=includeModifier?"relative_three":"relative_two";
    highlight("two-genes",!includeModifier);highlight("three-genes",includeModifier);
    const series=Object.entries(profiles.comparisons[group].values).map(([name,r],i)=>({
      name,point:r[key],extent:paired?r.uncertainty[key]:null,tint:i?rust:teal
    }));
    by("balance-limit").textContent=paired?"Range":"Uncertainty";
    rows("balance-table",ratioPlot("balance-plot","Relative GSR expression on a log scale",series,[-2.2,2.2],
      [[.25,"0.25"],[.5,"0.5"],[1,"1"],[2,"2"],[4,"4"]]));
    by("balance-kind").textContent=paired?
      "Log scale. Lines show approximate conservative uncertainty ranges for eight stromal and seven epithelial pairs. Both include 1.":
      "Log scale. Each captured cell contributes to its group mean. We lack the donor-level data required to show uncertainty here.";
    by("balance-warning").textContent=({
      paired:"The uterine cells came from the same people with endometriosis. These measurements do not establish a difference between cell types.",
      control:"The uterine controls came from three other donors. Cell counts differ across donors, so the result can change with their contributions.",
      affected:"These uterine cells came from people with endometriosis. Pooling across cells does not preserve the individual pairings.",
      adjacent:"The reference is tissue near peritoneal lesions in people with endometriosis. Local disease may affect it too."
    })[group];
  }
  function boundsPlot(){
    const group=profiles.bounds[by("bounds-scale").value];
    const series=group.map(v=>({
      name:v.name,point:v.observed_median_fold,
      extent:[v.extended_median_fold_low,v.extended_median_fold_high]
    }));
    rows("bounds-table",ratioPlot("bounds-plot","GCLC median ratios on a log scale",series,[-4.7,.54],
      [[.05,"0.05"],[.1,"0.1"],[.25,"0.25"],[.5,"0.5"],[1,"1"]]));
  }
  let limit=6;
  function evidence(){
    const words=by("search").value.toLowerCase().trim().split(/\s+/);
    const source=by("record-set").value;
    const collection=source==="registry"?D.registry.leads:D[source];
    const entries=collection.filter(r=>{
      const s=[r.id,r.source,r.setting,r.withdrawal,r.observation,r.limit,r.kind].join(" ").toLowerCase();
      return words.every(q=>s.includes(q));
    });
    by("entries").replaceChildren();
    by("count").textContent=Math.min(limit,entries.length)+" of "+entries.length+" matching records";
    if(!entries.length) el("p","No match in this selection. Try a different term.",by("entries"));
    for(const r of entries.slice(0,limit)){
      const article=el("article","",by("entries"));
      const left=el("div","",article),right=el("div","",article);
      el("h3",r.setting,left);
      el("a",r.id,left).href=r.link;
      if(source==="archives"||source==="registry"){
        el("small",r.source+" · "+r.kind,left);
        el("p",r.observation==="Topic only"?"Topic only. Check the original record for measurements and timing.":r.observation,right);
        if(r.ledger)el("p","This identifier is also in the main records.",right);
        if(r.source==="PACTR")el("p","The link opens the registry. Look up the listed study ID.",right);
      } else {
        el("small","Withdrawal evidence · "+r.withdrawal,left);
        el("p",r.observation,right);
        el("p",r.limit,right);
      }
    }
    by("more").hidden=entries.length<=limit;
  }
  function bind(id,fn,how="click"){by(id).addEventListener(how,fn);}
  bind("prior",()=>{denominator="stage";timed();});
  bind("earlier",()=>{denominator="early";timed();});
  bind("state",states,"change");
  bind("lineage",()=>{groupWeight=true;pool();});
  bind("pair",()=>{groupWeight=false;pool();});
  bind("parallel",()=>{denominator="parallel";timed();});
  bind("timed-gene",timed,"change");
  bind("study",tissue,"change");
  for(const id of ["signal-site","signal-gene","signal-ref"]) bind(id,signals,"change");
  bind("ep-share",()=>mixing(),"input");
  bind("site",()=>mixing("reference"),"change");
  bind("mix-gene",()=>mixing(),"change");
  bind("mix-reset",()=>mixing("reference"));
  bind("mix-test",()=>mixing("test"));
  bind("fraction",()=>{showFraction=true;simulate();});
  bind("amount",()=>{showFraction=false;simulate();});
  bind("supply",simulate,"input");
  bind("turnover",simulate,"input");
  bind("restore",()=>{by("supply").value=".5";by("turnover").value="1";showFraction=true;simulate();});
  bind("balance-ref",balance,"change");
  bind("two-genes",()=>{includeModifier=false;balance();});
  bind("three-genes",()=>{includeModifier=true;balance();});
  bind("bounds-scale",boundsPlot,"change");
  bind("registry-open",()=>{
    by("record-set").value="registry";by("search").value="";limit=6;evidence();
    by("record-set").focus({preventScroll:true});
    by("record-set").scrollIntoView({block:"center"});
  });
  bind("record-set",()=>{limit=6;evidence();},"change");
  bind("search",()=>{limit=6;evidence();},"input");
  bind("clear",()=>{by("search").value="";limit=6;evidence();by("search").focus();});
  bind("more",()=>{limit+=10;evidence();});
  function draw(){balance();boundsPlot();signals();timed();tissue();states();fluid();pool();simulate();}
  draw();mixing("reference");evidence();
  let frame=0;
  window.addEventListener("resize",()=>{cancelAnimationFrame(frame);frame=requestAnimationFrame(draw);});
})();
