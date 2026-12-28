* Asynchronous 500 kHz buck. Start unloaded and ramp the reference over 36 us.
.param vin=13.2 gain=11 ron=115m lval=4.7u dcr=35m cval=11u esr=8m
Vline in 0 {vin}
Vref ref 0 pwl(0 0 36u 3.3)
Vramp ramp 0 pulse(20m 1.02 0 1.90u 50n 50n 2u)

* Voltage feedback with line feedforward and lead compensation.
Eerr error 0 ref out {gain}
Efeed feed 0 ref 0 {(1.06/vin)}
Rfb error cmd 10k
Rfeed feed cmd 10k
Clead error cmd 330p
Rcomp cmd z 6k
Ccomp z 0 4.7n

Dfree 0 sw catch
.model catch d (is=60u n=1.06)
Rsnub sw sn 18
Csnub sn 0 47p
Lfilter sw tap {lval}
Rwinding tap out {dcr}
Rbank out bank {esr}
Cbank bank 0 {cval}
Rbleed out 0 10Meg
Iload out 0 pwl(0 0 10u 0.3 50u 0.3 50.1u 1.8)

.tran to=164u maxstep=100n maxsteps=2000000 rtol=2e-4 atol=1e-5
.measure light_max v(out) max from=44u to=50u
.measure light_min v(out) min from=44u to=50u
.measure droop v(out) min from=50u
.measure ready v(out) settled lower=3.18 upper=3.42 from=50.1u
.measure peak i(Lfilter) max
.measure heavy_max v(out) max from=154u
.measure heavy_min v(out) min from=154u

* Last five clock periods. Check the storage terms before using a power ratio.
.measure line i(Vline) integral from=154u
.measure output v(out) integral from=154u
.measure drive v(sw) integral from=154u
.measure charge i(Lfilter) integral from=154u
.measure i0 i(Lfilter) at=154u
.measure i4 i(Lfilter) at=162u
.measure i5 i(Lfilter) at=164u
.measure v0 v(bank) at=154u
.measure v4 v(bank) at=162u
.measure v5 v(bank) at=164u
