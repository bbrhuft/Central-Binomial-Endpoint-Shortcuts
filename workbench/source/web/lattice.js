const modularRelations = (() => {
  const {mod,inv,isqrt}=engine;
  const abs=x=>x<0n?-x:x;
  const floor=(x,d)=>x<0n?-((-x+d-1n)/d):x/d;
  const nearest=(n,d)=>floor(2n*n+d,2n*d);
  const dot=(a,b)=>a.reduce((sum,x,i)=>sum+x*b[i],0n);

  // Intersect the current integer lattice with one kernel over F_p. Distinct
  // primes impose their constraints simultaneously by CRT. Choosing a pivot
  // anew for each prime also handles bases with no globally invertible column.
  function impose(basis,row){
    const coefficients=[...row.x,-row.d],p=row.p;
    const values=basis.map(vector=>mod(dot(vector,coefficients),p));
    let pivot=-1,smallest;
    for(let i=0;i<values.length;i++){
      if(!values[i])continue;
      const norm=dot(basis[i],basis[i]);
      if(pivot<0||norm<smallest){pivot=i;smallest=norm;}
    }
    if(pivot<0)return false;
    const vector=basis[pivot],inverse=inv(values[pivot],p);
    for(let i=0;i<basis.length;i++){
      if(i===pivot||!values[i])continue;
      const factor=mod(values[i]*inverse,p);
      const centered=2n*factor>p?factor-p:factor;
      basis[i]=basis[i].map((x,j)=>x-centered*vector[j]);
    }
    basis[pivot]=vector.map(x=>x*p);
    return true;
  }

  // Fraction-free Gram-Schmidt. Projected squared length j is D[j+1]/D[j]
  // and mu(i,j) is lambda[i][j]/D[j+1].
  function gram(basis){
    const D=[1n],lambda=basis.map(()=>[]);
    for(let i=0;i<basis.length;i++){
      for(let j=0;j<=i;j++){
        let u=dot(basis[i],basis[j]);
        for(let k=0;k<j;k++)u=(D[k+1]*u-lambda[i][k]*lambda[j][k])/D[k];
        if(i===j)D.push(u);
        else lambda[i][j]=u;
      }
    }
    return {D,lambda};
  }

  async function reduce(basis,pulse){
    let state=gram(basis),k=1;
    while(k<basis.length){
      const pause=pulse();
      if(pause)await pause;
      const {D,lambda}=state;
      for(let j=k-1;j>=0;j--){
        const q=nearest(lambda[k][j],D[j+1]);
        if(!q)continue;
        basis[k]=basis[k].map((x,i)=>x-q*basis[j][i]);
        for(let i=0;i<j;i++)lambda[k][i]-=q*lambda[j][i];
        lambda[k][j]-=q*D[j+1];
      }
      if(3n*D[k]**2n<=4n*(D[k-1]*D[k+1]+lambda[k][k-1]**2n)){
        k++;
      }else{
        [basis[k-1],basis[k]]=[basis[k],basis[k-1]];
        state=gram(basis);
        k=Math.max(1,k-1);
      }
    }
    return state;
  }

  function constraints(sample,height){
    const groups=new Map(),denominatorPrimes=[];
    for(const row of sample){
      if(row.p<=height)denominatorPrimes.push(row.p);
      const coefficients=[...row.x,-row.d].map(x=>{
        const residue=mod(x,row.p);
        return 2n*residue>row.p?residue-row.p:residue;
      });
      const bound=height*coefficients.reduce((sum,x)=>sum+abs(x),0n);
      if(!bound)continue;
      const key=coefficients.join(",");
      let group=groups.get(key);
      if(!group){group={coefficients,modulus:1n};groups.set(key,group);}
      // The exact dot product is bounded. Once the combined modulus exceeds
      // that bound the congruence is equivalent to an integer equality.
      if(group.modulus){
        group.modulus*=row.p;
        if(group.modulus>bound)group.modulus=0n;
      }
    }
    return {denominatorPrimes,equations:[...groups.values()]};
  }

  async function find(train,holdout,width,maxHeight,pulse){
    const dim=width+1,height=BigInt(maxHeight);
    const basis=Array.from({length:dim},(_,i)=>Array.from({length:dim},(_,j)=>i===j?1n:0n));
    let constrained=0,modulus=1n;
    const targetBits=Math.max(256,4*dim*Math.ceil(Math.log2(2*maxHeight+1)));
    // A subset builds the candidate lattice. Checking every original row is
    // still mandatory, and every valid candidate belongs to this lattice.
    for(let i=train.length-1;i>=0;i--){
      if(!impose(basis,train[i]))continue;
      constrained++;
      modulus*=train[i].p;
      if(modulus.toString(2).length>=targetBits)break;
    }
    const {D,lambda}=await reduce(basis,pulse);
    const trainingConstraints=constraints(train,height), holdoutConstraints=constraints(holdout,height);
    const displayed=[], trainingOnly=[], visited=new Set();
    let trainMatches=0,allMatches=0,nodes=0,checks=0,complete=true;
    const nodeBudget=100000, checkBudget=2000000;
    const steps=Array(dim).fill(0n);
    function satisfies(group,vector){
      for(const p of group.denominatorPrimes){
        checks++;
        if(vector[width]%p===0n)return false;
      }
      for(const row of group.equations){
        checks++;
        const value=dot(row.coefficients,vector);
        if(row.modulus?value%row.modulus!==0n:value!==0n)return false;
      }
      return true;
    }
    function consider(vector){
      const den=vector[width];
      if(den<=0n||vector.some(x=>abs(x)>height)||vector.reduce(lab.gcd,0n)!==1n)return;
      const key=vector.join(",");
      if(visited.has(key))return;
      visited.add(key);
      if(!satisfies(trainingConstraints,vector))return;
      trainMatches++;
      const sample={numerators:vector.slice(0,width),denominator:den,verified:holdout.length};
      if(satisfies(holdoutConstraints,vector)){
        allMatches++;
        if(displayed.length<12)displayed.push(sample);
      }else if(trainingOnly.length<4){
        sample.verified=holdout.filter(row=>den%row.p!==0n&&(dot(row.x,sample.numerators)-den*row.d)%row.p===0n).length;
        trainingOnly.push(sample);
      }
    }
    // Reduced vectors often recover the rational relation immediately.
    for(const vector of basis)consider(vector[width]<0n?vector.map(x=>-x):vector);

    async function enumerate(j,rn,rd){
      if(++nodes>nodeBudget||checks>checkBudget){complete=false;return;}
      if(nodes%64===0){
        const pause=pulse();
        if(pause)await pause;
      }
      if(j<0){
        const vector=Array(dim).fill(0n);
        for(let i=0;i<dim;i++)if(steps[i])
          for(let k=0;k<dim;k++)vector[k]+=steps[i]*basis[i][k];
        consider(vector);
        return;
      }
      let center=0n;
      for(let i=j+1;i<dim;i++)center-=steps[i]*lambda[i][j];
      const den=D[j+1],scale=den*D[j], bound=isqrt(rn*scale/rd);
      const lo=-floor(bound-center,den),hi=floor(bound+center,den);
      if(lo>hi)return;
      const suggestion=nearest(center,den);
      let left=suggestion<lo?lo:suggestion>hi?hi:suggestion,right=left+1n;
      while(complete&&(left>=lo||right<=hi)){
        const takeLeft=right>hi||(left>=lo&&abs(left*den-center)<=abs(right*den-center));
        const count=takeLeft?left--:right++;
        const delta=count*den-center;
        const num=rn*scale-delta*delta*rd, denom=rd*scale;
        const g=lab.gcd(num,denom);
        steps[j]=count;
        await enumerate(j-1,num/g,denom/g);
      }
    }
    // The squared Euclidean radius encloses the entire coefficient box.
    await enumerate(dim-1,BigInt(dim)*height**2n,1n);
    return {trainMatches,allMatches,candidates:displayed,trainingOnly,
      algorithm:"Modular kernels with CRT and exact LLL",latticePrimes:constrained,
      searchNodes:nodes,complete};
  }
  return {find};
})();
