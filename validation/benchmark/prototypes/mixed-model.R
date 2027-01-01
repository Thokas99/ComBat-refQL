blup<-function(d,shrink=TRUE,honest=TRUE,y=log_cpm_tmm(d$counts)){
 X<-model.matrix(~group,d["group"]); Z<-model.matrix(~batch,d["batch"])[,-1,drop=FALSE]; W<-cbind(X,Z); p<-ncol(X);q<-ncol(Z);n<-nrow(X)
 f<-eBayes(lmFit(y,W),trend=TRUE); s2<-f$s2.post; raw<-f$sigma^2; C<-chol2inv(chol(crossprod(W))); D<-f$coefficients[,p+1:q]; Cd<-C[p+1:q,p+1:q]
 m<-apply(D,2,median)
 # robust empirical covariance of true batch effects
 R<-sweep(D,2,m); lim<-apply(R,2,mad)*4; ok<-rowSums(abs(R)>rep(lim,each=nrow(R)))==0
 T<-crossprod(R[ok,])/sum(ok)-mean(s2[ok])*Cd; e<-eigen(T,TRUE); T<-e$vectors%*%diag(pmax(e$values,1e-6),q)%*%t(e$vectors)
 out<-y; XtXi<-solve(crossprod(X)); c0<-XtXi[p,p]
 if(!shrink){e<-list(values=rep(1e6,q),vectors=diag(q));T<-diag(1e6,q)}
 # heavy tails: genes far from the average get a wider prior (t prior, 4 df)
 S<-lapply(seq_len(nrow(y)),function(g){
  V<-T+s2[g]*Cd; h<-sum(R[g,]*solve(V,R[g,])); lambda<-if(shrink)max(1,(h+4)/(q+4)) else 1
  Ti<-solve(T*lambda); A<-crossprod(W)/s2[g]; A[p+1:q,p+1:q]<-A[p+1:q,p+1:q]+Ti
  b<-c(crossprod(W,y[g,])/s2[g]); b[p+1:q]<-b[p+1:q]+Ti%*%m
  Vb<-solve(A); th<-Vb%*%b; yy<-y[g,]-Z%*%th[p+1:q]
  fit<-X%*%(XtXi%*%crossprod(X,yy)); r<-yy-fit; now<-sum(r^2)/(n-p)
  want<-raw[g]*Vb[p,p]/s2[g]/c0
  fit+r*if(honest)sqrt(want/now) else 1})
 out[]<-do.call(rbind,lapply(S,c)); list(log=out)}
