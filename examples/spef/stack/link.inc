* SPEF 2 nets, 4 pins, 0 grounded boundary capacitors
* p1 I I 'east/rx:A'
* p2 I O 'west/tx:Z'
* p3 I O 'east/tx:Z'
* p4 I I 'west/rx:A'
.subckt link p1 p2 p3 p4
Rbridge_16 ./n_westOut ./n1 180.0
Rbridge_17 ./n1 ./n_eastIn 220.0
Cbridge_13 ./n1 0 6e-14
Cbridge_14 ./n1 ./n2 1.2e-13
Rbridge_27 ./n_eastOut ./n2 180.0
Rbridge_28 ./n2 ./n_westIn 220.0
Cbridge_24 ./n2 0 6e-14
Reast_21 p3 ./n3 25.0
Reast_22 ./n3 ./n_eastOut 40.0
Ceast_17 ./n3 0 9.000000000000001e-15
Ceast_18 ./n_eastOut 0 2.4000000000000002e-14
Ceast_19 ./n_eastOut ./n_eastIn 1.2000000000000001e-14
Reast_33 ./n_eastIn p1 50.0
Ceast_29 ./n_eastIn 0 2.1000000000000002e-14
Ceast_30 p1 0 2.0000000000000003e-14
Rwest_21 p2 ./n4 15.0
Rwest_22 ./n4 ./n_westOut 20.0
Cwest_17 ./n4 0 5.000000000000001e-15
Cwest_18 ./n_westOut 0 1.6e-14
Cwest_19 ./n_westOut ./n_westIn 8e-15
Rwest_33 ./n_westIn p4 30.0
Cwest_29 ./n_westIn 0 1.5000000000000002e-14
Cwest_30 p4 0 1.2000000000000001e-14
.ends link
.stitch Xlink link ab p2=Xwest.Xtx.Z(inv) p1=Xeast.Xrx.A(inv)
.stitch Xlink link ba p3=Xeast.Xtx.Z(inv) p4=Xwest.Xrx.A(inv)
