const assert=x=>{if(!x)throw Error("assert")};let opposite=0,angular=0,triples=0,orders=0,remaining=0;
for(let n=40;n<=100;n+=12){let q=n/4,h=n/2,r=Math.floor(n/20);for(let x=q-r;x<=q+r;x++)for(let a=-r;a<=r;a++)for(let c=h-r;c<=h+r;c++){assert(h<((a-x)%n+n)%n);assert(((c-x)%n+n)%n<h);opposite++}}
for(let n=40;n<=100;n+=12){
 let q=n/4,h=n/2,r=Math.floor(n/20);
 for(let b=-r;b<=r;b++)for(let c=q-r;c<=q+r;c++)for(let e=h-r;e<=h+r;e++)for(let f=3*q-r;f<=3*q+r;f++){
  if(!(e>b+h&&f<c+h&&f-b<=3*q&&e-c>=q))continue;
  assert(f-e<q&&f-e>0);angular++;
  for(let a=-r;a<=b;a++)for(let d=c;d<=q+r;d++){assert(e>a+h&&f<d+h);assert(e-a>h&&f-d<h);triples++;}
 }
}
for(let a=0;a<5;a++)for(let c=a+1;c<7;c++)for(let b=c+1;b<9;b++)for(let d=b+1;d<11;d++)for(let e=c+1;e<d;e++)for(let f=a+1;f<b;f++){
 if(e===f)continue;orders++;
 assert(a<c&&c<e&&f<b&&b<d);
 if(f<e){assert(a<f&&f<e&&f<e&&e<d);assert(Math.max(c,f)<Math.min(b,e));remaining++;}
 else {assert(a<c&&c<e&&e<f&&f<b&&b<d);assert(a<e&&e<f&&f<d&&c<e&&e<f&&f<b);}
}
console.log(JSON.stringify({opposite,angular,triples,orders,remaining}));
