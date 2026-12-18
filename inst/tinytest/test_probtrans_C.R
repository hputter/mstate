# probtrans_C() used to fail with method_pt = "exp" (relevant_matrices_exp was
# never defined). Check it against probtrans(), for both directions.

tmat <- trans.illdeath()
tg <- data.frame(illt=c(1,1,6,6,8,9),ills=c(1,0,1,1,0,1),
                 dt=c(5,1,9,7,8,12),ds=c(1,1,1,1,1,1),
                 x1=c(1,1,1,0,0,0),x2=c(6:1))
tglong <- msprep(time=c(NA,"illt","dt"),status=c(NA,"ills","ds"),
                 data=tg,keep=c("x1","x2"),trans=tmat)
tglong <- expand.covs(tglong,c("x1","x2"))
cx <- coxph(Surv(Tstart,Tstop,status)~x1.1+x2.2+strata(trans),
            data=tglong,method="breslow")

# These covariate values give dA > 1, where "exp" is needed
newdata <- data.frame(trans=1:3,x1.1=c(0,0,0),x2.2=c(0,3,0),strata=1:3)
msf <- msfit(cx,newdata,trans=tmat,variance=FALSE)
int_mat <- mstate:::get_intensity_matrices(msf)
states <- seq_len(nrow(tmat))

# Forward, cutoff at the last event time: same as probtrans()
pt <- probtrans(msf,predt=0,method_pt="exp",variance=FALSE)
ptC <- mstate:::probtrans_C(int_mat,predt=0,cutoff=max(int_mat$unique_times),
                            direction="forward",method_pt="exp",as.df=TRUE)
for (s in states) expect_equal(ptC[[s]],pt[[s]])

# Forward, earlier cutoff: same as probtrans() up to the cutoff
ptC <- mstate:::probtrans_C(int_mat,predt=0,cutoff=8,
                            direction="forward",method_pt="exp",as.df=TRUE)
for (s in states) expect_equal(ptC[[s]],pt[[s]][pt[[s]]$time<=8,])

# Fixed horizon, with predt at an event time (8) and between event times (8.5)
for (predt in c(8,8.5)) {
  pt <- probtrans(msf,predt=predt,direction="fixedhorizon",method_pt="exp",
                  variance=FALSE)
  ptC <- mstate:::probtrans_C(int_mat,predt=predt,cutoff=0,
                              direction="fixedhorizon",method_pt="exp",as.df=TRUE)
  for (s in states) expect_equal(ptC[[s]],pt[[s]])
}
