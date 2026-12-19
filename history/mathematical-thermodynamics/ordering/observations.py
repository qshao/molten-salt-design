"""Manual readings. Pixel convention: x right, y down from crop origin.
Use pdftoppm -f PAGE -l PAGE -scale-to SIZE -x X -y Y -W W -H H -png -singlefile.
Original sources, hashes and caveats in sources.md.
"""
import numpy as np
# Capelli Fig. 3.3. Crop 43 4880 770 1510 1770 1330.
# x, center of error bar, half length. For overlapped bars use triangle
# centroid and nan rather than inventing a cap.
hk={
1176:[[145,272,np.nan],[277.5,519,14.5],[584,901,26],[869,1004.5,29],
      [1236.5,794.5,22.5],[1408,562.5,15.5],[1556,345,np.nan]],
1360:[[148.5,244,np.nan],[288,458,21],[581,781.5,37.5],[790,859,41],
      [878.5,871.5,41.5],[1102,797,38],[1282,649.5,30.5],
      [1414,504.5,23.5],[1541.5,331,14.5]]}
# Only the interior experimental symbols. No endpoints, solidus or eutectic.
# Sangster and Pelton Fig. 1, crop 7 4400 1830 3030 1330 950.
na=[[211,490.5],[328,571],[446,665],[561,757.5],[677.5,616.5],
    [793,498],[909,398.5],[1026,307.5],[1143,199]]
# Fig. 2, crop 8 4480 500 3100 1300 950.
kf=[[171,212],[267,283],[334,350],[503,517],[539,582],
    [851,528],[975,385],[1057,304.5],[1123.5,249.5],[1182,209.5]]
# y position of ticks on each axis, linearly interpolate across scan.
yticks={1:([600,700,800,900,1000],[847,675.5,501.5,326,152.5],[843,671,499,325,151]),
        2:([450,550,650,750,850],[868,690,512,335,159.5],[866,689,511,333,157.5])}

def mixing(t):
    a,b,c=np.array(hk[t]).T
    return (a-41)/1680.5,(39.5-b)*6000/1236,c*6000/1236

def phase(j):
    a,b=np.array(na if j==1 else kf).T
    if j==1:
        w=(a-93)/(1166-2*b/850)
        li=1-w
    else:
        w=(a-(68+2*b/870))/(1178+2*b/870)
        li=w
    ticks,left,right=map(np.array,yticks[j])
    C=np.array([np.interp(-v,-((1-u)*left+u*right),ticks) for u,v in zip(w,b)])
    return li,C+273.15
