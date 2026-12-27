* Mirch five-pin teaching model. All potentials reference node 0.
* Input error current is limited by antiparallel junctions.
* Its mirror charges the dominant pole. A transresistance buffer
* reads the pole's bleed current. The output load sees 50 ohms.
.model clip d (is=1e-12 n=1)
.subckt amp plus minus vp vn out
Rinput plus minus 1Meg
Gdiff 0 error plus minus 1m
Dpos error 0 clip
Dneg 0 error clip
Rlimit error tap 2.2k
Vsense tap 0 0
Fmirror 0 pole Vsense 1
Rpole pole read 100k
Vread read 0 0
Cpole pole 0 200p
Vhigh vp hi 0.9
Vlow lo vn 0.9
Dhigh pole hi clip
Dlow lo pole clip
Hdrive drive 0 Vread 100k
Rout drive out 50
Ridle vp vn 50k
.ends amp
