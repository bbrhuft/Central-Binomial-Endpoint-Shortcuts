const timing = (() => {
  let sampledStep;

  // Sample the browser's clock once. Some browsers expose only whole
  // milliseconds. Use their observed step to avoid implying extra digits.
  function clockStep(now=()=>performance.now()){
    const start=now();
    let previous=start,step=Infinity;
    for(let i=0;i<60000;i++){
      const t=now(),increment=t-previous;
      if(increment>0)step=Math.min(step,increment);
      if(t-start>=4)break;
      previous=t;
    }
    return Number.isFinite(step)?step:null;
  }
  function annotate(row){
    if(row.timingSource!=="Browser"||row.browserClockStep!==undefined)return;
    if(sampledStep===undefined)sampledStep=clockStep();
    row.browserClockStep=sampledStep;
  }
  function format(row){
    const value=row.milliseconds,step=row.browserClockStep;
    if(!Number.isFinite(value)||value<0)return "—";
    if(value===0){
      if(row.timingSource==="Browser"&&step===null)return "Below clock resolution";
      return "<"+(step>1.000001?Math.ceil(step-0.000001):1);
    }
    if(!row.timingSource&&Number.isInteger(value))return String(value);
    if(value<0.0005)return "<0.001";
    const digits=step>0?Math.max(0,Math.min(3,Math.ceil(-Math.log10(step)-0.000001))):3;
    return value.toFixed(digits);
  }
  function description(row){
    if(row.timingSource==="Native")return "Native calculation. Browser processing and transport excluded.";
    if(row.timingSource==="Headless")return "Headless calculation.";
    if(row.timingSource==="Browser")
      return row.browserClockStep>=0.999999?"Browser calculation · coarse clock":"Browser calculation";
    return "";
  }
  return {clockStep,annotate,format,description};
})();
