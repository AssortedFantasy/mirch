.subckt pack p q params: r=1k
Xcall p q wrapper
.subckt wrapper x y
Xtop x y LEG
.ends
.include leg.inc
.ends pack
