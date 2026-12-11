#!/bin/bash
cd "$(dirname "$0")"
export WIN=10 VSW=5; T=out5/d1_N400_r0.1.theta
THETA=$T VMC=6 nohup ./sum43 1600 0.1 1 60 80 40 51 out6/e2_N1600_r0.1 2>>out6/log.txt >/dev/null &
THETA=$T VMC=10 nohup ./sum43 400 0.1 1 50 100 50 52 out6/e2_N400_r0.1_P50 2>>out6/log.txt >/dev/null &
THETA=$T VMC=10 nohup ./sum43 400 0.1 1 400 100 50 53 out6/e2_N400_r0.1_P400 2>>out6/log.txt >/dev/null &
THETA=$T VMC=10 nohup ./sum43 400 0.03 1 200 100 50 54 out6/e2_N400_r0.03 2>>out6/log.txt >/dev/null &
THETA=$T VMC=10 nohup ./sum43 800 0.03 1 100 100 50 55 out6/e2_N800_r0.03 2>>out6/log.txt >/dev/null &
THETA=$T VMC=10 nohup ./sum43 800 0.3 1 100 100 50 56 out6/e2_N800_r0.3 2>>out6/log.txt >/dev/null &
#!/bin/bash
cd "$(dirname "$0")"
export WIN=10 VSW=5; T=out5/d1_N400_r0.1.theta
THETA=$T VMC=4 nohup ./sum43 400 0.03 1 60 100 50 61 out6/e3_N400_r0.03 2>>out6/log.txt >/dev/null &
THETA=$T VMC=4 nohup ./sum43 400 0.3 1 60 100 50 62 out6/e3_N400_r0.3 2>>out6/log.txt >/dev/null &
#!/bin/bash
cd "$(dirname "$0")"
export WIN=10 VSW=5
THETA=out6/e3_N400_r0.3.theta VMC=4 nohup ./sum43 800 0.3 1 60 80 40 71 out6/e4_N800_r0.3 2>>out6/log.txt >/dev/null &
#!/bin/bash
cd "$(dirname "$0")"
export WIN=10 VSW=5
THETA=out6/e1_N800_r0.1.theta VMC=6 nohup ./sum43 1600 0.1 1 30 100 40 81 out6/e5_N1600_r0.1 2>>out6/log.txt >/dev/null &
#!/bin/bash
cd "$(dirname "$0")"
export WIN=10 VSW=5
THETA=out6/e1_N800_r0.1.theta VMC=2 nohup ./sum43 800 0.1 1 50 80 50 91 out6/e6_N800_r0.1_rep 2>>out6/log.txt >/dev/null &
