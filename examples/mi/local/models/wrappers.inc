* Different formal pin orders. Native geometry arguments are in micrometres.
.subckt n_unit gate out well src drawn=1 channel=1
.param stripe={drawn/2}
MN1 out gate src well nf w={stripe*1u} l={channel*1u}
MN2 out gate src well nf w={stripe*1u} l={channel*1u}
.ends n_unit

.subckt p_unit src well out gate drawn=2 channel=1
MP out gate src well pf w={drawn*1u} l={channel*1u}
.ends p_unit
