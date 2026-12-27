* ngspice cross-check of the 2 kohm, 32-slot history through sensor sample 720.
* A low/high pair every 320 us. Cancel the fall at 22*320 us - 5 us.
Vscan base 0 PULSE(-1 1 155u 1u 1u 159u 320u)
Vreverse ref base PWL(0 0 7035u 0 7036u 2)
* Separate conductance ramps for acquisition and precharging the hold cap.
Vgate clk 0 PULSE(1 0 200n 1p 1p 9.799998u 10u)
Vopen op 0 PULSE(0 1 210n 1n 1n 9.778u 10u)
Breset ref adc I=v(op)*v(ref,adc)/1000
Btrack pin adc I=v(clk)*v(pin,adc)/2000
Rsource pin 0 10k
Cpin pin 0 1u ic=0
Cadc adc 0 10p ic=-1
.options method=gear reltol=1e-7 abstol=1e-16 vntol=1e-13 chgtol=1e-21
.tran 20n 7191u 7190u 20n uic
.measure tran last find v(adc) at=7190200n
.end
