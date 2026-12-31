* SPEF 2 nets, 4 pins, 0 grounded boundary capacitors
* p1 P I 'A'
* p2 I I 'top/rx:D0'
* p3 P I 'B'
* p4 I I 'top/rx:D1'
.subckt pair p1 p2 p3 p4
R32 p1 p2 1000.0
C29 p2 0 1e-13
C30 p2 p4 5e-14
R42 p3 p4 1000.0
C39 p4 0 1e-13
.ends pair
