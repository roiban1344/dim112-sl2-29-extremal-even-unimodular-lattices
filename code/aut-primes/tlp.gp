\\ C: P x D coefficient matrix of basis; CW: P x D coefficient matrix of W(basis)
lpdata(p,k,s,P)=
{
  my(chi, mf, B, D, C, at, mfB, MC, BB, CB);
  if(s%2==0, if(k%2, return(0)); chi=1, my(Dp=(-1)^k*p); if(Dp%4!=1, return(0)); chi=Dp);
  mf=mfinit([p,k,chi],4); B=mfbasis(mf); D=#B;
  if(D==0, return(0));
  C=matrix(P,D,j,i,0); for(i=1,D, my(v=mfcoefs(B[i],P-1)); for(j=1,P, C[j,i]=v[j]));
  at=mfatkininit(mf,p); mfB=at[1]; MC=at[2];
  if(type(mfB)=="t_INT", CB=C,
     BB=mfbasis(mfB); CB=matrix(P,#BB,j,i,0); for(i=1,#BB, my(v=mfcoefs(BB[i],P-1)); for(j=1,P, CB[j,i]=v[j])));
  [C, CB*MC];
}
thetavec(G,P)= my(v=qfrep(G,P-1,1)); concat([1],2*Vec(v));
\\ ratio lambda with CW*c = thd/lambda  => returns lambda (must be constant)
calib(dat,G,p,P)=
{
  my(C=dat[1], CW=dat[2], th=thetavec(G,P)~, c, w, thd, r);
  c=matinverseimage(C,th); if(#c==0, error("theta not in space"));
  w=CW*c; thd=thetavec(p*G^-1,P)~;
  r=vector(P,j, if(w[j]==0, if(thd[j]==0,"z","BAD"), thd[j]/w[j]));
  r;
}
E4s(P)= 1+240*sum(n=1,P,sigma(n,3)*x^n)+O(x^P);
subsx(f,m,P)= subst(truncate(f),x,x^m)+O(x^P);
blockser(G,P)= my(v=qfrep(G,P-1,1)); 1+2*sum(j=1,P-1,v[j]*x^j)+O(x^P);
servec(f,P)= vector(P,j,polcoef(f,j-1));
\\ calib from series th, thd
calib2(dat,th,thd,P)=
{
  my(C=dat[1], CW=dat[2], c, w, r, tv=servec(th,P)~, tdv=servec(thd,P)~);
  c=matinverseimage(C,tv); if(#c==0, error("theta not in space"));
  w=CW*c;
  vector(P,j, if(w[j]==0, if(tdv[j]==0,"z","BAD"), tdv[j]/w[j]));
}
echel(dat)= my(C=dat[1],CW=dat[2],ir=matindexrank(C)[1],T=matrix(#ir,#ir,a,b,C[ir[a],b])^-1); [C*T, CW*T, ir];
