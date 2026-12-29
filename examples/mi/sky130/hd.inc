* For the pinned SKY130 HD MOS schematics and resolved SI model cards.
* The source calls X devices with dimensions in micrometres.
* Supply both w and l. Keep body wiring and zero wrapper layout defaults.
.subckt sky130_fd_pr__nfet_01v8 d g s b params: w=0 l=0
Mdev d g s b sky130_fd_pr__nfet_01v8 w={w*1u} l={l*1u}
+ nf=1 ad=0 as=0 pd=0 ps=0 sa=0 sb=0 sd=0 nrd=0 nrs=0
.ends
.subckt sky130_fd_pr__pfet_01v8_hvt d g s b params: w=0 l=0
Mdev d g s b sky130_fd_pr__pfet_01v8_hvt w={w*1u} l={l*1u}
+ nf=1 ad=0 as=0 pd=0 ps=0 sa=0 sb=0 sd=0 nrd=0 nrs=0
.ends
