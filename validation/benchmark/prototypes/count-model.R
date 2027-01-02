# Counts version of mixed-model.R. Every quantity comes from the negative-binomial
# fit. Needs combatrefql loaded; `d` is a draw from data.R.
glm_counts<-function(d,cap=10,honest=TRUE,diag=FALSE,ref=NULL){
 M<-combat_fit(combat_prepare(d$counts,d$batch,d$group, verbose = FALSE),reference=ref, verbose = FALSE); f<-M$fit; batch<-relevel(d$batch,M$reference); src<-batch!=M$reference
 g0<-rownames(f$fitted.values); y<-d$counts[g0,]; mu<-pmax(f$fitted.values,1e-4); w<-mu/(1+M$dispersion$dispersion*mu)
 X<-model.matrix(~group,d["group"]);Z<-model.matrix(~batch)[,-1,drop=FALSE];W<-cbind(X,Z);p<-ncol(X);q<-ncol(Z);n<-nrow(X);i<-p+1:q
 B<-t(qr.coef(qr(W),t(log(pmax(mu,1e-8))-as.matrix(edgeR::expandAsMatrix(f$offset,dim(mu)))))) # same model, reference coding
 s2<-f$s2.post%||%f$var.post; raw<-f$deviance/pmax(f$df.residual.adj%||%f$df.residual,.5); s2<-pmax(s2,1)
 G<-nrow(y); I<-lapply(seq_len(G),function(g)crossprod(W,w[g,]*W)/s2[g])
 Cd<-t(vapply(I,function(a)c(solve(a+diag(1e-8,p+q))[i,i]),numeric(q*q))); D<-B[,i,drop=FALSE]
 tr<-rowSums(Cd[,seq(1,q*q,q+1),drop=FALSE]); good<-tr<=quantile(tr,.75); m<-apply(D[good,,drop=FALSE],2,median)
 R<-sweep(D,2,m); ok<-good&rowSums(abs(R)>rep(4*apply(R[good,,drop=FALSE],2,mad),each=G))==0
 e<-eigen(crossprod(R[ok,,drop=FALSE])/sum(ok)-matrix(colMeans(Cd[ok,,drop=FALSE]),q),TRUE);T<-e$vectors%*%diag(pmax(e$values,1e-6),q)%*%t(e$vectors)
 res<-(y-mu)/mu; within<-res; E<-matrix(0,G,n); k<-numeric(G); cells<-lapply(levels(batch)[-1],function(b)which(batch==b))
 for(g in seq_len(G)){V<-T+matrix(Cd[g,],q);l<-max(1,(sum(R[g,]*solve(V,R[g,]))+4)/(q+4));Ti<-solve(T*l)
  A<-I[[g]];b<-A%*%B[g,];A[i,i]<-A[i,i]+Ti;b[i]<-b[i]+Ti%*%m;V<-solve(A+diag(1e-8,p+q));del<-(V%*%b)[i]; E[g,]<-Z%*%del
  sw<-sqrt(w[g,]);z<-W%*%B[g,]-E[g,]+res[g,];h<-qr(X*sw);now<-sum(qr.resid(h,z*sw)^2)
  for(j in cells)within[g,j]<-qr.resid(qr(X[j,,drop=FALSE]*sw[j]),res[g,j]*sw[j])/sw[j]
  cc<-chol2inv(chol(crossprod(X*sw)))[p,p]; want<-(n-p)*sum((res[g,]*sw)^2)/(n-p-q)*(V[p,p]/s2[g])/cc
  k[g]<-sqrt(max(1,1+(want-now)/max(sum((within[g,src]*sw[src])^2),1e-8)))}
 k<-pmin(k,cap);if(!honest)k[]<-1;if(diag)print(quantile(k,c(.05,.5,.95,1)))
 o<-d$counts;o[g0,]<-round(y*exp(-E)+(k-1)*within*mu*exp(-E)) ;o[g0,][o[g0,]<0]<-0;o[,!src]<-d$counts[,!src];list(counts=o)}
