1 ns RC charging from a discharged capacitor
V1 in 0 1
R1 in a 1k
C1 a 0 1p ic=0
.save v(a) @c1[i]
.tran 1p 1n uic
.print tran @c1[i]
.meas tran half find @c1[i] at=.5n
.meas tran last find @c1[i] at=1n
.end
