const analysisView = (() => {
  function plot(canvas,caption,points){
    const box=canvas.parentElement;box.hidden=!points.length;
    if(!points.length)return;
    const width=canvas.clientWidth;if(!width)return;
    const height=230, ratio=Math.min(3,globalThis.devicePixelRatio||1);
    canvas.width=Math.round(width*ratio);canvas.height=Math.round(height*ratio);
    const g=canvas.getContext("2d");g.scale(ratio,ratio);
    const left=34,right=width-14,top=16,bottom=height-36;
    const log=p=>{const s=String(p),n=Math.min(14,s.length);return Math.log10(Number(s.slice(0,n)))+s.length-n;};
    let lo=Infinity,hi=-Infinity,max=1,minP=points[0].p,maxP=minP,bounds=0;
    for(const x of points){const l=log(x.p);lo=Math.min(lo,l);hi=Math.max(hi,l);max=Math.max(max,x.v);
      if(x.p<minP)minP=x.p;if(x.p>maxP)maxP=x.p;if(!x.exact)bounds++;}
    const X=p=>hi===lo?(left+right)/2:left+(log(p)-lo)/(hi-lo)*(right-left);
    const Y=v=>bottom-v*(bottom-top)/max;
    g.font="12px system-ui";g.textAlign="right";
    for(let i=0;i<=max;i++){
      const y=Y(i);g.strokeStyle="#cbd7d3";g.beginPath();g.moveTo(left,y);g.lineTo(right,y);g.stroke();
      g.fillStyle="#324c48";g.fillText(String(i),left-7,y+4);
    }
    const short=p=>{const s=String(p);return s.length<=9?s:s[0]+"."+s.slice(1,3)+"e"+(s.length-1);};
    g.save();g.textAlign="center";g.translate(10,(bottom+top)/2);g.rotate(-Math.PI/2);g.fillText("Valuation",0,0);g.restore();
    g.textAlign="left";g.fillText(short(minP),left,bottom+17);
    if(minP!==maxP){g.textAlign="right";g.fillText(short(maxP),right,bottom+17);}
    g.textAlign="center";g.fillText("Prime p (log scale)",(left+right)/2,height-3);
    for(const a of points){
      const x=X(a.p),y=Y(a.v);
      g.beginPath();
      if(a.exact){g.fillStyle="#116652";g.arc(x,y,3,0,Math.PI*2);g.fill();}
      else{g.strokeStyle="#9b5219";g.lineWidth=1.5;g.moveTo(x,y-4);g.lineTo(x-3.5,y+3);g.lineTo(x+3.5,y+3);g.closePath();g.stroke();}
    }
    caption.textContent=points.length+" comparisons · solid circles: exact valuation ("+(points.length-bounds)+") · open triangles: lower bound ("+bounds+"). Select a prime in the results table for its exact value.";
    canvas.setAttribute("aria-label","Discrepancy valuation against prime, logarithmic horizontal scale. "+caption.textContent);
  }
  function modelText(model,t){
    if(model.reason)return model.reason;
    const percent=model.tail.upperPower10!==undefined?"below 10^(−"+model.tail.upperPower10+")":
      model.tail.value>0&&model.tail.value<0.00001?model.tail.value.toExponential(3):(100*model.tail.value).toFixed(2)+"%";
    return model.hits.length+" of "+model.count+" testable primes reach valuation "+t+
      ". Expected "+model.mean.toFixed(5)+". Probability of at least "+model.hits.length+" under the model: "+percent+".";
  }
  return {plot,modelText};
})();
