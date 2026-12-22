'use strict';
const picks=[...document.querySelectorAll('select')];
function draw(){
 const bits=picks.map(s=>Number(s.value)),counts=Array(8).fill(0);
 for(const s of picks)for(const opt of s.options)opt.disabled=bits.includes(+opt.value)&&s.value!==opt.value;
 for(const x of words)counts[bits.reduce((r,j)=>2*r+((x>>j)&1),0)]++;
 document.getElementById('plot').innerHTML=counts.map((v,i)=>{
  const p=100*v/words.length;
  return '<div class="row"><span>'+i.toString(2).padStart(3,'0')+'</span><span aria-hidden="true" class="track" style="--w:'+5*p+'%"></span><span>'+v+'</span><span>'+p.toFixed(2)+'%</span></div>';
 }).join('');
}
for(const s of picks)s.addEventListener('change',draw);
draw();
