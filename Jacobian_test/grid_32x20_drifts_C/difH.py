def difH_hr(yyc,    jtanh = -0.0175,    jw = 0.0045,   jexp = 25.0,    jg = 2.0,    d1 = 0.03,   d2 = 0.5,  d3=1.0, jw2=0.005, jtanh2=0.0153    ):
    from numpy import zeros,tanh,exp

    ny = len(yyc)-2
    ret=zeros((ny+2,))

    #.. ny=31 case jtanh = 6 so yyc[6] = -0.01746249
    #              jw = 1.5 so dyyc ~ abs(yyc[6]-yyc[4.5]) or abs(yyc[6]-yyc[7.5])
    #                 ~ 0.005 or 0.004, let's say 0.0045
    #              jtanh2 = 25 so yyc[25] = 0.0153079
    #              jw2 = 2.0 so dyyc ~ abs(yyc[25]-yyc[23]) or abs(yyc[25]-yyc[27])
    #                  ~ 0.00467 or 0.0062, let's say 0.005
    for i in range(ny+2):
        ret[i]=(d2 + (d1-d2) * (tanh( (yyc[i]-jtanh)/jw ) + 1 ) / 2.0 +  (d3-d1) * (tanh( (yyc[i]-jtanh2)/jw2 ) + 1 ) / 2.0 )

    return ret

def kyeH_hr(yyc,    jtanh = -0.0398,   jw = 0.006,   chi_core = 0.5, chi_edge = 0.25, chi3=0.5, chi4=10.0, chi5=80., jexp=16., jg=4. ,j3=0.00554, jfar=0.01, jsfar=0.015 ):
    from numpy import zeros,tanh,exp

    ny = len(yyc) - 2
    #iysptrx = 18
    ret=zeros(ny+2)

    #.. ny=31 case jtanh = 4 so yyc[4] = -0.02434111
    #              jw = 6 so dyyc ~ abs(yyc[4]-yyc[10])
    #                 ~ 0.016 or 0.0188, let's say 0.017
    #              jtanh = 1 so yyc[1] = -0.03980645
    #              jw = 1 so dyyc ~ abs(yyc[1]-yyc[0]) or abs(yyc[1]-yyc[2])
    #                 ~ 0.003 or 0.006, let's say 0.006
    #              iysptrx+5 so yyc[iysptrx+5] = 0.00554799
    #              jfar = 23 so yyc[jfar] = 0.01063889
    #              jsfar = 28 so yyc[jsfar] = 0.02540343

    for i in range(ny + 2):
        ret[i]=( chi_core + 0.5 * ( tanh( ( yyc[i] - jtanh ) / jw ) + 1 ) * (chi_edge-chi_core))

    #for i in range(iysptrx+5, ny + 2):
    for i in range(2,ny+2):
      if yyc[i]>=j3:
        ret[i]=chi3
      if yyc[i-1]<j3 and yyc[i]>=j3:
        if yyc[i]-j3 <= j3-yyc[i-1]:
            iy3 = i
            ret[iy3]=chi3
        else:
            iy3= i-1
            ret[iy3]=chi3

    #for i in range(jfar, ny + 2):
    for i in range(2,ny+2):
      if yyc[i]>=jfar:
        ret[i]=chi4
      if yyc[i-1]<jfar and yyc[i]>=jfar:
        if yyc[i]-jfar <= jfar-yyc[i-1]:
            iy4 = i
            ret[iy4]=chi4
        else:
            iy4 = i - 1
            ret[iy4]=chi4

    #for i in range(jsfar, ny + 2):
    for i in range(2,ny+2):
      if yyc[i]>=jsfar:
        ret[i]=chi5
      if yyc[i-1]<jsfar and yyc[i]>=jsfar:
        if yyc[i]-jsfar <= jsfar-yyc[i-1]:
            iy5 = i
            ret[iy5]=chi5
        else:
            iy5 = i - 1
            ret[iy5] = chi5

    ret[iy5-1]=(chi4+chi5)/2.
    ret[iy4-1]=(chi4+chi3)/2.
    ret[iy3-1]=(chi3+chi_edge)/2.

    return ret

'''
yyc = [-0.03778633, -0.02704424, -0.01255983, -0.00691214, -0.00385308,
       -0.00192362, -0.00057393,  0.00055445,  0.00183784,  0.00359622,
        0.00617803,  0.01020165,  0.01670374,  0.02073457]

psin = [0.89998947, 0.9285875 , 0.96706747, 0.98196314, 0.99000624,
       0.99506178, 0.99854446, 1.00129745, 1.00422499, 1.00823962,
       1.01435865, 1.02414217, 1.04009081, 1.04999144]

import matplotlib.pyplot as plt

fig,ax = plt.subplots(1,1,figsize=(4,2.5))
ax1 = ax
ax1.plot(psin,difH_hr(yyc,jtanh = -0.01, jw = 0.003, d1 = 0.3, d2 = 1.0, d3 = 2.),label = 'D')
ax1.plot(psin,kyeH_hr(yyc,jtanh = -0.015, jw = 0.003, chi_core=2.0, chi_edge=0.5, chi3=3.0, chi4=5.0, chi5=5.0),label = 'kye')

fig,ax = plt.subplots(1,1,figsize=(4,2.5))
ax1 = ax
ax1.plot(yyc,psin,label = 'PsiN')

plt.show()
'''
