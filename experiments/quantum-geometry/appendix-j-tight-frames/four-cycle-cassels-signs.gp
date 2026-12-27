\\ Real signs of the image of the 4-Selmer group in the 2-Selmer group on the twenty-four bases.
\\ Needs casselssigns.so built by four-cycle-cassels-signs.sh (PARI/GP 2.15.4).
default(parisizemax,2000000000);
V=[4,24,25,88;32,-12,14,2;10,30,29,-4];q=matdiagonal([1,7,7])/7884;G=V~*q*V;
scales=[1,772/675,4/3,773/507];
checks=0;
ok(c,msg)=if(!c,error(msg));checks++;
setup(j,r,sg)={my(k=setminus([1,2,3,4],[1,j]));a=G[1,k[1]];b=G[1,k[2]];c=G[j,k[1]];d=sg*G[j,k[2]];
  F=(1-x^2)*(1-y^2)-r*(a^2+b^2+c^2+d^2)+2*r*((a*c+b*d)*x+(a*b+c*d)*y-(a*d+b*c)*x*y)+r^2*(a*d-b*c)^2;
  D1=1-x^2-r*(a^2+c^2)+2*r*a*c*x;D2=1-x^2-r*(b^2+d^2)+2*r*b*d*x;quart=D1*D2;
  ok(poldisc(F,y)==4*quart&&poldisc(quart)!=0,"base curve");};
install("ellcasselssigns","Gp",,"./casselssigns.so");
TYPE=[["A","A","A","A","A","A","N","N"],["A","A","R","R","C","R","C","R"],["A","A","R","R","R","C","R","R"]];
{for(j=2,4,for(k=1,4,forstep(sg=1,-1,-2,my(r=scales[k],ty=TYPE[j-1][2*k-1+(sg<0)]);if(ty=="N",next);setup(j,r,sg);
  my(E=ellminimalmodel(ellinit(ellfromeqn(y^2-quart))),out=ellcasselssigns(E),R=out[1],S=out[2]);
  ok(type(S)=="t_MAT","sign matrix");
  ok(matsize(S)[1]==3,"three real embeddings");
  \\ every column is a sign vector of a class: zero (identity component) or two negative signs (the oval)
  for(i=1,matsize(S)[2],my(w=vecsum(S[,i]));ok(w==0||w==2,"sign pattern"));
  \\ the columns span the image of Sel_4 in Sel_2, of dimension 1 + r2 (one rational 2-torsion class)
  ok(matsize(S)[2]==1+R[2],"dimension of the kernel");
  ok((S!=0)==(ty!="R"),"real image");
  if(ty=="C",ok(R[2]==4,"rank bound"));
  print([j,k,sg,ty,R[2..3],S!=0]))));
print("PASS ",checks," checks");}
