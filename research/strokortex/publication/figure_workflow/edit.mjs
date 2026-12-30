import {PresentationFile,FileBlob} from '@oai/artifact-tool';
import fs from 'node:fs';
if (!process.env.STROKORTEX_PRESENTATION_UTILS) throw new Error('Set STROKORTEX_PRESENTATION_UTILS to the file URL of artifact_tool_utils.mjs');
const {makeSpeakerNotesParagraphs} = await import(process.env.STROKORTEX_PRESENTATION_UTILS);
const ppt=await PresentationFile.importPptx(await FileBlob.load("source.pptx"));
const v=JSON.parse(fs.readFileSync('verified.json','utf8'));
const data=v.data,black='#000000',no={fill:'none',width:0},white='#FFFFFF',font='Arial';
const chartOrder=[],meta={};
const fontPolicy={basis:'reference',families:['Arial'],referencePath:process.cwd()+'/source.pptx',referenceSha256:'878db7c9501a271692346863d1baa8ec37b6f80705163ab9e94c5e4f31e19a32'};
fs.writeFileSync('font.json',JSON.stringify(fontPolicy));
let s,i;
function text(name,x,y,w,h,txt,size,b=false,align='left',old=null) {
 const pos={left:x,top:y,width:w,height:h};
 const o=old??s.shapes.add({name,geometry:'textbox',position:pos,fill:'none',line:no});
 o.position=pos;o.name=name;o.text=txt;
 o.text.style={typeface:font,fontSize:size+'pt',bold:b,color:black,alignment:align,verticalAlignment:'middle',wrap:'none',autoFit:'none',insets:0};
 return o
}
let old;
function start(n,cues,sources){
 i=n;s=ppt.slides.items[n-1];
 old=Object.fromEntries(s.shapes.items.map(sh=>[sh.name,sh]));
 for(const c of [...s.charts.items])s.charts.deleteById(c.id);
 for(const a of s.shapes.items.slice())if(a.name.startsWith('直接')||!a.text.toString())a.delete();
 text('Figure number',780,19,265,36,'Strokortex   Figure '+n,12.5,true,'right',old['Figure number']);
 s.speakerNotes.text=makeSpeakerNotesParagraphs({cues,sources});
}
function head(k,x,y,w,title){
 if(title.endsWith('.'))throw Error(title);
 text('Panel heading',x,y,w,37,k+'   '+title,i===3?13:13.5,true,'left',old[k]);
}
function chart(k,x,y,w,h,style,title,min,max,major,options={}){
 let id=i+k;
 let d=data[id],categories=d.categories;
 let specs={style,title,min,max,major,...options};meta[id]=specs;
 chartOrder.push(id);
 const axis={visible:true,textStyle:{typeface:font,fontSize:'11.5pt',fill:black},line:{style:'solid',fill:black,width:1.1},tickLabelPosition:'low',majorGridlines:null,minorGridlines:null};
 const tx={typeface:font,fontSize:'11.5pt',fill:black};
 const bar=style==='bar',series=d.series.map(([name,arr,color],j)=>{
  let fill= color==='#91B9AF'?'#3973A4':color;
  const series={name,categories,values:arr.map(x=>Number(x.toFixed(8))),fill,line:style==='slope'?{style:'solid',fill,width:2.4}:no};
  if(!bar)series.marker={symbol:(options.symbol||['circle','diamond','triangle'])[j],size:options.size||9,fill,line:{fill:white,width:0.85,style:'solid'}};
  if(options.label&&(!options.labelOne||options.labelOne===j))series.dataLabels={showValue:true,showLegendKey:false,showCategoryName:false,showSeriesName:false,showPercent:false,showBubbleSize:false,numberFormatCode:options.fmt||'0.00',numberFormatSourceLinked:false,position:bar?'outEnd':(options.label[j]||'top'),textStyle:{...tx,fontSize:'11pt'}};
  return series;
 });
 const q=s.charts.add(bar?'bar':'line',{position:{left:x,top:y,width:w,height:h},categories,series,
 hasLegend:series.length>1,legend:{position:'top',overlay:false,textStyle:{...tx,fontSize:(options.lsize||11.5)+'pt'}},
 barOptions:{direction:'column',grouping:'clustered',gapWidth:options.gap||480,overlap:-48,varyColors:false},lineOptions:{grouping:'standard',smooth:false},
 xAxis:{...axis,position:'bottom',textStyle:{...tx,fontSize:(options.catSize||11.5)+'pt'}},
 yAxis:{...axis,min,max,majorUnit:major,position:'left',numberFormatCode:options.tickFmt||'0',majorGridlines:{style:'solid',fill:'#D8E3E5',width:.82},title:{text:title,textStyle:{...tx,bold:false}}},
 chartFill:white,plotAreaFill:white,chartLine:no,plotAreaLine:no});
 q.name='Figure '+id;
}
function blend(a,b,t){
 let f=c=>[1,3,5].map(q=>parseInt(c.slice(q,q+2),16));
 return '#'+f(a).map((k,j)=>Math.round(k+(f(b)[j]-k)*Math.min(1,t)).toString(16).padStart(2,'0')).join('')
}
function matrix(x,y,widths,heights,cells,colors,bodyCol,bodyRow){
 const w=widths.reduce((a,b)=>a+b,0),h=heights.reduce((a,b)=>a+b,0);
 const t=s.tables.add({rows:heights.length,columns:widths.length,left:x,top:y,width:w,height:h,columnWidths:widths,values:cells});
 t.styleOptions={headerRow:false,bandedRows:false,firstColumn:false};
 t.borders.assign({style:'solid',fill:white,width:2.5});
 for(let r=0;r<heights.length;r++){
  t.rows[r].height=heights[r];
  for(let c=0;c<widths.length;c++){
   const cell=t.getCell(r,c),val=colors[r]?.[c];
   const isData=c>=bodyCol&&r>=bodyRow;
   cell.fill=val||white;cell.margins={left:3,right:3,top:1,bottom:1};cell.anchor='center';
   cell.text.style={typeface:font,fontSize:(isData?12:11.5)+'pt',bold:r===0||isData,color:black,alignment:c===0?'left':'center',verticalAlignment:'middle',autoFit:'none',wrap:'none',insets:0};
  }
 }
 return t
}
const fmt=(x,places=2)=>x===null?'NA':x.toFixed(places).replace('-','−');
start(3,[
'CHOOSE compares two batches of organoids from one H9 cell line. Batch 1 to 2 means training in batch 1 and evaluation in batch 2.',
'Panels A to C score individual targets. The shared forecast reduces mean squared error (MSE) relative to the same-target forecast by 7.24% and 2.97% across all queries. Panel B also shows the zero-change comparator. Whiskers in panel C span the minimum and maximum across 16 paired sampling draws. They describe sampling variation within a pool.',
'Panels D and E score the mean response across targets. Panel E crosses training and scoring references in a post hoc analysis. Other denotes other targets and NTC denotes non-targeting controls. Darker shading marks a larger increase in MSE relative to zero change.'
],['CHOOSE, Zenodo 8074791. Panels A to D use the original Figure 3 data.','Panel E uses the verified CHOOSE archive, choose_extension/complete/per_draw.csv. Each cell combines 16 draws with equal weight for each pool.']);
head('A',36,86,495,'Shared prediction in brain organoids');
head('B',557,86,489,'Absolute error across all queries');
chart('A',27,133,503,307,'pair','MSE reduction vs same target (%)',0,25,5,{label:['left','top'],size:10});
chart('B',546,133,510,307,'dots','MSE (× 10⁻³)',10,12.5,.5,{tickFmt:'0.0',label:['left','right','left'],size:9});
head('C',36,466,645,'Shared versus same-target prediction by pool');
text('Draw range key',697,466,348,37,'Range across 16 paired draws',11.5,false,'right');
chart('C',27,512,1028,294,'range','MSE reduction (%)',0,14,2,{label:['right'],size:8});
head('D',36,832,490,'Mean response by reference');
chart('D',26,882,506,307,'pair','MSE reduction vs zero (%)',-22,0,4,{label:['right','left'],size:10});
head('E',557,832,495,'Training and scoring references');
text('Heatmap units',557,880,490,34,'Mean response, MSE reduction vs zero (%)',11.5,false,'center');
const h3=[['Held out','Train on','Test on other','Test on NTC'],...v.ref.map((rr,j)=>[j<2?'Batch 2':'Batch 1',j%2?'NTC':'Other',...rr.map(t=>fmt(t))])];
const hc=[[],...v.ref.map((rr,j)=>[null,null,...rr.map(t=>blend('#FAF6EE','#DE8659',Math.abs(t)/66.1))])];
matrix(557,922,[116,101,137,134],[42,44,44,44,44],h3,hc,2,1);
text('Reference key',552,1154,500,34,'Other = other targets. NTC = non-targeting controls.',11,false,'center');
start(4,[
'Lines in panel A pair each method across transfer directions. Each endpoint represents a different held-out batch from the H9 line.',
'Each supported query has its true target among candidates with at least two training pools in that cell class. Each direction uses the training batch named first.',
'Panel E pairs the measured query with a zero vector for each eligible pool. The same-target templates stay fixed. A zero query ranks templates by magnitude. The first three pools come from batch 2 and the next six from batch 1.',
'Pool 137120 contributes to the forward comparison in Figure 3C. It has no eligible queries for identification. The nine pools are technical units from the H9 line. The comparison by pool is descriptive.'
],['CHOOSE, Zenodo 8074791. Panels A to D use the original Figure 4 data.','Panel E uses journal_identification/diagnostic/pools.csv, same_target, measured and zero_query. The measured values match journal_identification/results/pools.csv under the supported class and NTC_depth criteria.']);
head('A',36,86,1000,'Target identification in both directions of batch transfer');
chart('A',27,133,1028,326,'slope','Top-1 accuracy (%)',8,36,4,{label:['left','left','left','left'],symbol:['circle','triangle','diamond','square'],size:9});
head('B',36,470,324,'Pairwise ranking');
head('C',379,470,326,'All 36 targets');
head('D',722,470,325,'Training support');
text('Support counts',715,517,335,29,'52 of 115 and 69 of 397 queries',10.5,false,'center');
chart('B',24,517,337,301,'dots','Pairwise accuracy (%)',45,70,5,{size:8,lsize:10.5,catSize:10.5,label:['left','left','right']});
chart('C',367,517,337,301,'pair','Top-1 accuracy (%)',2,3,.2,{tickFmt:'0.0',label:['top','bottom'],lsize:10.5,catSize:10.5});
chart('D',710,548,344,270,'stem','Eligible queries (%)',0,60,15,{label:['top'],size:10,catSize:10.5});
head('E',36,844,1000,'Target identification by held-out pool');
chart('E',26,889,1029,332,'pair','Top-1 accuracy (%)',0,50,10,{size:9,symbol:['diamond','circle'],label:['bottom','top'],labelOne:1});
start(5,[
'Panel A reports the reduction in MSE for the shared prediction relative to the same-target prediction. Parentheses give query counts. The heatmap displays each cell class separately. Teal denotes a reduction and orange denotes an increase. NA marks combinations with no eligible queries.',
'The donor estimate first averages each model’s MSE over cell classes, then computes the relative reduction. The four donor estimates and the cell-class values have different denominators.',
'Panel E counts correct first choices without weighting. ARX, NEUROD2, SOX2 and ZNF219 each have 14 queries. NR2E1 has 13.'
],['GSE284197, human cortical slices. Original Figure 5, panels A to E.','Heatmap derived from journal_cortex/query.csv, primary analysis, non-targeting controls, 69 queries. Donor order follows donor.csv.']);
head('A',36,86,1000,'Shared versus same-target prediction across four cortical donors');
chart('A',26,144,472,297,'stem','MSE reduction (%)',-3,15,3,{label:['right'],size:10});
text('Cell class units',505,134,537,31,'MSE reduction by cell class (%)',11.5,true,'center');
const cc=[['Cell class','D1','D2','D3','D4'],...v.cell.map((rr,j)=>[['Excitatory neurons','Inhibitory neurons','Oligodendrocytes','Radial glia'][j],...rr.map(t=>fmt(t))])];
matrix(507,171,[186,88,88,88,88],[37,44,44,44,44],cc,[[],...v.cell.map(rr=>[null,...rr.map(t=>t===null?'#E9EDF1':blend('#FAFBF8',t<0?'#EA9366':'#57B6A6',Math.abs(t)/18))])],1,1);
text('NA key',508,397,532,32,'NA = no eligible queries for this donor and cell class.',11,false,'center');
head('B',36,466,489,'Absolute error by reference');
head('C',553,466,490,'Sensitivity to inclusion criteria');
chart('B',26,513,507,297,'bar','MSE (× 10⁻³)',0,8,2,{gap:500});
text('Comparator note',548,514,500,27,'Shared versus same-target prediction',11.5,false,'center');
chart('C',544,545,510,265,'stem','MSE reduction (%)',0,12,3,{label:['top'],size:9});
head('D',36,836,493,'Target identification by donor');
head('E',553,836,490,'Correct first choices by gene');
chart('D',25,882,508,312,'dots','Accuracy (%)',0,100,20,{label:['bottom','top'],fmt:'0.00',size:9});
chart('E',543,882,512,312,'pair','Correct first choices',0,16,4,{size:9,catSize:10.5});
start(6,[
'Each fold holds out one donor. The microglia comparison spans seven combinations of stimulus and exposure time. Each monocyte donor contributes 90 cytokine conditions.',
'In panels C and D, vertical segments link predictions for the same donor. They show the difference between the two predictors. The two studies use different gene sets and controls.'
],['Original Figure 6, GSE186301 and the Parse Human Cytokine Dictionary. The four microglial donors contribute 28 queries and 12 monocyte donors contribute 1,080 queries.']);
head('A',36,86,490,'RNA prediction across donors');
head('B',554,86,491,'Condition identification from RNA');
chart('A',26,132,507,313,'bar','MSE reduction vs zero (%)',0,90,15,{label:true,gap:500});
chart('B',544,132,510,313,'pair','Top-1 accuracy (%)',0,90,15,{label:['top','top'],size:10});
head('C',36,471,1000,'Microglia across seven combinations of stimulus and time');
chart('C',26,518,1029,302,'pair','MSE reduction vs zero (%)',30,90,10,{label:['bottom','top'],size:10});
head('D',36,846,1003,'CD14 monocytes across 90 cytokine conditions');
text('Donor index',26,1220,1029,28,'Held-out donor',11.5,false,'center');
chart('D',26,893,1029,327,'pair','MSE reduction vs zero (%)',-10,50,10,{size:8});
fs.writeFileSync('meta.json',JSON.stringify({chartOrder,meta}));
for(let a of ppt.slides.items.slice(0,2))a.delete();
console.log('Panels',chartOrder,'slides',ppt.slides.items.length);
await (await PresentationFile.exportPptx(ppt)).save('plates.pptx');
fs.writeFileSync('sources.json',JSON.stringify(Object.fromEntries(chartOrder.map((id,t)=>['ppt/slides/charts/chart'+(t+1)+'.xml',id==='4E'?'CHOOSE. journal_identification/diagnostic/pools.csv. Top-1 accuracy in percent for same-target templates, measured and zero queries by pool.':'Strokortex, Figures.pptx. Figure '+id+'. '+meta[id].title]))));

