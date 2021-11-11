import numpy as np
import math
import csv
from plotting import *
from numerics import *

# global parameters
Gamma = 3
sizefact = 3
size = sizefact * 50
material = [[1] * size for i in range(size)]
#COUNT = 0

numerics_set_sizefact(sizefact,size)
plotting_set_sizefact(sizefact,size)

def gen_edges():

    prfl = [
    [22.400000000000000,0.00000000000000000],
    [22.365196078431374,-0.23547880690737522],
    [19.79166666666667,-0.6279434850863392],
    [17.585784313725494,-0.9419152276295097],
    [15.196078431372552,-1.883830455259023],
    [15.07352941176471,-4.7880690737833564],
    [15.747549019607849,-7.770800627943483],
    [16.05392156862745,-10.518053375196228],
    [16.66666666666667,-13.108320251177393],
    [17.585784313725494,-15.62009419152276],
    [18.56617647058824,-18.367346938775505],
    [19.607843137254907,-21.19309262166405],
    [20.83333333333334,-23.46938775510204],
    [22.30392156862745,-25.90266875981161],
    [24.142156862745104,-28.257456828885395],
    [26.102941176470594,-30.612244897959187],
    [28.860294117647065,-32.49607535321821],
    [31.556372549019613,-33.28100470957614],
    [34.742647058823536,-33.98744113029827],
    [37.56127450980392,-34.065934065934066],
    [40.563725490196084,-34.14442700156986],
    [43.50490196078432,-34.222919937205646],
    [46.568627450980394,-34.301412872841446],
    [49.387254901960794,-34.301412872841446],
    [50.000000000000001,-34.301412872841446]
    ]


    n=0
    xi = round(sizefact*prfl[0][0])
    eta = 0
    etap = eta
    ret = []

    while (n+1)<len(prfl):
#       skn = math.sqrt( (prfl[n][0]-xi/sizefact)**2 + (prfl[n][1]-eta/sizefact)**2 ) 
       nnext = min(n+1,len(prfl)-1)
#       snn = math.sqrt( (prfl[n][0]-prfl[nnext][0])**2 + (prfl[n][1]-prfl[nnext][1])**2 ) 
       n = n + max( 0, int(np.sign( abs(xi/sizefact-prfl[n][0]) - abs(prfl[nnext][0]-prfl[n][0]) + 1e-15)) )
       nnext = min(n+1,len(prfl)-1)
       etap=eta
       print("y(n), y(k), slope(xn,xi,xn+1), y(n+1): %g, %g, %g(%g,%g,%g), %g "%(
           prfl[n][1],
           ( prfl[n][1] + ( prfl[nnext][1]-prfl[n][1])*abs(xi/sizefact-prfl[n][0])*
                             max(0, 1.0/abs(prfl[nnext][0]-prfl[n][0]-1e-15) ) ),
           ( abs(xi/sizefact-prfl[n][0])*
                             max(0, 1.0/abs(prfl[nnext][0]-prfl[n][0]-1e-15) ) ),
           prfl[n][0], xi/sizefact, prfl[nnext][0],

           prfl[nnext][1]))

       eta = math.floor(sizefact * abs(prfl[n][1] + (prfl[nnext][1]-prfl[n][1])*(xi/sizefact-prfl[n][0])*max(0,1.0/(prfl[nnext][0]-prfl[n][0]-1e-15))) )
       print("etap --- eta = %d --- %d"%(etap,eta))
       for i in range(etap,eta+1):
           ret.append([i,xi])
       xi = xi + int(np.sign(prfl[nnext][0]-prfl[n][0]))
#       if(n==10):
#           break




    return ret

#def increment():
#    global COUNT
#    COUNT = COUNT+1

#def profile0func2(j):
#    x = j / sizefact
#    return -sizefact * (-59.417 * math.exp(-0.228 * x))
#
#c1 = 34.5
#c2 = 5.983393
#c3 = 0.175613
#
#def profile0func(j):
#    x = j / sizefact
#    return sizefact * (34.5 - math.exp(5.983393 - 0.175613 * x))
#
#def max1(a,b):
#    return ( (a+b) - abs(a-b) ) /2;
#def max2(a,b):
#    return a - ((a-b)&((a-b)>>31)) # or>>63
#
#
#edge1 = [[profile0func(j), j] for j in range(int(14.4706* sizefact), size)]
#edge2 = [[profile0func2(j), j] for j in range(int(14.4706 * sizefact), int(25 * sizefact))]
#edge = edge1 + edge2

def gen_edges_circle(rad=10.0):
    ret = []
    for j in range(int((50-rad)*sizefact),50*sizefact+1):
        x = j / sizefact
        xp = (j-1) / sizefact
        ysq = max( 0.0, rad*rad - ( 50.0 - x ) * ( 50.0 - x ) )
        ysqp = max( 0.0, rad*rad - ( 50.0 - xp ) * ( 50.0 - xp ) )
        yp = sizefact * np.sqrt( ysqp )
        y = sizefact * np.sqrt( ysq )
        for i in range(math.floor(yp),math.floor(y)+1):
            ret.append([i,j])
        
    return  ret



#edge=gen_edges_circle(30.0)
edge=gen_edges()
print(edge)

def initialize(profile):
    for i in range(0, size):
        for j in range(0, size):
            profile[i][j] = sdf(i,j,edge)

Vx = 24.0  # nm/min
Vy = 30.0  # nm/min
Vxy = 0.5  # nm/min
#Vxy = 12.0  # nm/min


def etch_rate(x, y):
#    rate_vector = 30.0 * np.array( [x, y] / np.sqrt(x * x + y * y) )
#    return rate_vector
    if (x == 0 and y == 0):
        return [0, 0]
    rate_vector = [x, y] / np.sqrt(x * x + y * y)  * sizefact / 60.0
    if (x == 0):
        return rate_vector * Vy  # nm/min
    elif (y == 0):
        return rate_vector * Vx  # nm/min
    elif (abs(x / y) > 1):
        return rate_vector * ((abs(x) - abs(y)) / abs(x) * Vy + abs(y) / abs(x) * Vxy)
    else:
        return rate_vector * ((abs(y) - abs(x)) / abs(y) * Vx + abs(x) / abs(y) * Vxy)





def etch(profile):
    initialize(profile)
    dt = 0.05  # in sec
    fulltime = 30.0 #30  # sec
    for t in range(0, int(fulltime / dt)):

        g = gradient(profile)

#        profiletmp = [[1] * size for i in range(size)]

        print("iteration number %d"%(t))
        if (t % 50 == 0):
            phivsx(profile, "phivsx%04d.png" % (t))
            gxvsx(g, "gvsx%04d.png" % (t))
            heatmap(profile, "silicon%04d.png" % (t))

        # predictor-corrector time stepping

        # predictor step
        for i in range(0, size):
            for j in range(0, size):
                V = np.array(etch_rate(g[i][j][0], g[i][j][1]))
                #V = [-24*3/60,0]
                H0 = ((V[0] * g[i][j][0] + V[1] * g[i][j][1]))
                alphavec = alpha_local(profile, g, V, i, j, etch_rate)
                visc = - Gamma * (alphavec[0] * (dright(profile,i,j,1) - dleft(profile,i,j,1))/2.0
                                + alphavec[1] * (dbottom(profile,i,j,1) - dtop(profile,i,j,1))/2.0)
                H = max(0, H0  + visc)
                #profiletmp[i][j] = profile[i][j] + (-1) * dt * H
                profile[i][j] = profile[i][j] + (-1) * dt * H

                if (H <= 0):
                    print("H0: %g\n"%(H0))
                    print("Visc: %g\n"%(visc))
                    print("Vel: [%g, %g], abs(Vel) = %g\n"%(V[0],V[1],np.sqrt(V[0]*V[0] + V[1]*V[1])))
                    print("alpha: [%g, %g]\n"%(alphavec[0],alphavec[1]))
                    print("grad: [%g, %g]\n"%(g[i][j][0],g[i][j][1]))
                    print("[i, j]: [%d, %d]; phi: %g\n"%(i,j,profile[i][j]))
                    print("dright: %g; dleft: %g; (dr+dl)/2: %g; (dr-dl)/2: %g\n"%( dright(profile,i,j,1) , dleft(profile,i,j,1),(dright(profile,i,j,1) +
                        dleft(profile,i,j,1))/2.0,(dright(profile,i,j,1) - dleft(profile,i,j,1))/2.0))
                    print("dbottom: %g; dtop: %g; (dr+dl)/2: %g; (dr-dl)/2: %g\n"%( dbottom(profile,i,j,1) , dtop(profile,i,j,1),(dbottom(profile,i,j,1) +
                        dtop(profile,i,j,1))/2.0,(dbottom(profile,i,j,1) - dtop(profile,i,j,1))/2.0))


                if( H < 0 ):
                    raise Exception("Negative Hamiltonian")

        # corrector step
    #    gcorr = gradient(profiletmp)
    #    for i in range(0, size):
    #        for j in range(0, size):
    #            V = np.array(etch_rate(gcorr[i][j][0], gcorr[i][j][1])) * sizefact / 60.0
    #            #V = [-24*3/60,0]
    #            Hcorr = ((V[0] * gcorr[i][j][0] + V[1] * gcorr[i][j][1]))
    #            visc = - Gamma * (alpha(g, V, i, j, etch_rate)[0] * (dright(profile,i,j,1) - dleft(profile,i,j,1))
    #                            + alpha(g, V, i, j, etch_rate)[1] * (dbottom(profile,i,j,1) - dtop(profile,i,j,1)))
    #            H = Hcorr  + visc
    #            profile[i][j] = profile[i][j] + (-1) * dt * H
    #
    #            if (H < 0):
    #                print("Negative Hamiltonian")
    return profile


def fault(profile):
    fault_list = []
    best_fault = 0
    list_of_points = []
    y = []
    for i in range(0, size):
        for j in range(0, size):
            if (material[i][j] <= 0):
                list_of_points.append(
                    [float(j / sizefact), -float(i / sizefact)]) 
                y.append(float(i / sizefact))
                break
    xp = []
    yp = []
    with open('final_profile.csv') as csvfile:
        final_profile_reader = csv.reader(csvfile)
        for row in final_profile_reader:
            xp.append(float(row[0]))
            yp.append(-float(row[1]))
    x = np.interp(y, yp, xp)
    fault = 0
    for i in range(0, len(list_of_points)):
        fault += abs((list_of_points[i][0] - x[i]))
    fault_list.append(fault)
    if (len(fault_list) > 1):
        if (fault_list[-1] < best_fault):
            best_fault = fault_list[-1]
    else:
        best_fault = fault_list[0]

    print("\n", 'Result fault from expected profile:', best_fault)

#======================================================================#

print("\n", '================ INITIAL PROFILE ===============', "\n")
initialize(material)
#phivsx(material,"phivsx0.png")
# make_mask(1)
# print_profile(material)
# heatmap_grad(gradient(material))
# phivsy(material,"phivsy0.png")
#heatmap(material, "material.png")

final_silicon = etch(material)

print("\n", '================= FINAL PROFILE =================', "\n")
# print_profile(final_silicon)
# fault(final_silicon)
heatmap(final_silicon, "final_silicon.png")
# heatmap_grad(gradient(final_silicon))
# phivsy(final_silicon,"phivsyfin.png")
