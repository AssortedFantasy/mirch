* SPEF 1 nets, 3 pins, 0 grounded boundary capacitors
* p1 I I 'path/far:A'
* p2 I O 'path/tx:Y'
* p3 I I 'path/near:A'
.subckt wires p1 p2 p3
R31 p2 ./n1 120.0
R32 ./n1 p3 100.0
R33 ./n1 p1 1600.0
C26 p2 0 4e-15
C27 ./n1 0 1.0000000000000002e-14
C28 p3 0 8e-15
C29 p1 0 3.5e-14
.ends wires
.stitch Xwires wires Xpath.mid p2=Xpath.Xtx.Y(inv) p1=Xpath.Xfar.A(inv) p3=Xpath.Xnear.A(inv)
