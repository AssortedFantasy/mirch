* Three pairs of loaded inverters. Only the final stage has variable load.
.subckt inv a y rail params: load=10f
Mn y a 0 0 nmod w=1u l=180n
Mp y a rail rail pmod w=2u l=180n
Cload y 0 {load}
.ends inv

.subckt pair a y rail params: load=10f
Xfirst a mid rail inv
Xlast mid y rail inv load={load}
.ends pair

.subckt chain in rail params: tail=20f
Xp in p rail pair
Xq p q rail pair
Xr q out rail pair load={tail}
.ends chain
