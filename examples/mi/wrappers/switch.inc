.subckt switch_dut d g s b params: total=1.6u fingers=2
.param width={total/fingers}
M1 d g s b nd w={width} l=180n m={fingers}
+ ad={width*150n} as={width*150n} pd={2*(width+150n)} ps={2*(width+150n)}
.ends switch_dut
