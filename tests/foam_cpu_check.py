import numpy as np

MASK = 0xffffffff
def hashU(x):
    x = np.asarray(x, dtype=np.uint64) & np.uint64(MASK)
    x = (x ^ (x >> 16)) & np.uint64(MASK)
    x = (x * np.uint64(0x7feb352d)) & np.uint64(MASK)
    x = (x ^ (x >> 15)) & np.uint64(MASK)
    x = (x * np.uint64(0x846ca68b)) & np.uint64(MASK)
    x = (x ^ (x >> 16)) & np.uint64(MASK)
    return x

def hash31(px, py, pz, seed):
    ix = np.floor(px).astype(np.int64).astype(np.uint64) & np.uint64(MASK)
    iy = np.floor(py).astype(np.int64).astype(np.uint64) & np.uint64(MASK)
    iz = np.floor(pz).astype(np.int64).astype(np.uint64) & np.uint64(MASK)
    h = (ix * np.uint64(0x9E3779B1)) & np.uint64(MASK)
    h = (h ^ ((iy * np.uint64(0x85EBCA77)) & np.uint64(MASK))) & np.uint64(MASK)
    h = (h ^ ((iz * np.uint64(0xC2B2AE3D)) & np.uint64(MASK))) & np.uint64(MASK)
    h = (h ^ ((np.uint64(seed) * np.uint64(0x27D4EB2F)) & np.uint64(MASK))) & np.uint64(MASK)
    return (hashU(h) & 0xFFFFFF).astype(np.float64) / 16777216.0

def vnoise3(p, seed):
    x, y, z = p[...,0], p[...,1], p[...,2]
    ipx, ipy, ipz = np.floor(x), np.floor(y), np.floor(z)
    fx, fy, fz = x-ipx, y-ipy, z-ipz
    wx = fx*fx*(3-2*fx); wy = fy*fy*(3-2*fy); wz = fz*fz*(3-2*fz)
    def h(dx,dy,dz): return hash31(ipx+dx, ipy+dy, ipz+dz, seed)
    n000=h(0,0,0); n100=h(1,0,0); n010=h(0,1,0); n110=h(1,1,0)
    n001=h(0,0,1); n101=h(1,0,1); n011=h(0,1,1); n111=h(1,1,1)
    x00 = n000+(n100-n000)*wx; x10 = n010+(n110-n010)*wx
    x01 = n001+(n101-n001)*wx; x11 = n011+(n111-n011)*wx
    y0 = x00+(x10-x00)*wy; y1 = x01+(x11-x01)*wy
    return y0+(y1-y0)*wz

def _erf(v):
    try:
        from scipy.special import erf
    except Exception:
        erf = np.vectorize(math.erf)
    return erf(v)

import math
def foamBellUniform(n, sigma):
    return np.clip(0.5 + 0.5*_erf((n-0.5)/(sigma*1.41421356)), 1e-5, 1-1e-5)

def foamNoise3D(x, seed):
    n = np.clip(vnoise3(x, seed), 0, 1)
    return foamBellUniform(n, 0.19)

WATER_SIGMA = np.array([0.42,0.070,0.048])
def km(d, a, phi, age, gammaW, cDirt):
    a = max(a, 1e-5)
    sigma_s = 1.5*phi/a
    c_org = 0.8*(1-np.exp(-max(age,0)/120.0))
    sigma_a = gammaW*(1-phi)*WATER_SIGMA + (c_org*20.0)*np.array([0.35,0.65,1.00]) + cDirt
    sigma_a = np.maximum(sigma_a, 0)
    sig_tot = np.maximum(sigma_s + sigma_a, 1e-6)
    b = np.sqrt(sigma_a/sig_tot)
    Rinf = (1-b)/(1+b)
    tau = sig_tot*max(d, 0)
    e1 = np.exp(-b*tau); e2 = np.exp(-2*b*tau)
    denom = np.maximum(1 - Rinf*Rinf*e2, 1e-6)
    return np.clip(Rinf*(1-e2)/denom,0,1), np.clip((1-Rinf*Rinf)*e1/denom,0,1)

def eval_patch(Ft, Fr, age, N=200000, seed=123):
    rng = np.random.default_rng(seed)
    p = np.stack([rng.uniform(-50,50,N), rng.uniform(-50,50,N)], axis=1)
    wp_y = np.full(N, 1.0)
    X = np.stack([p[:,0], wp_y*1.5+1.37, p[:,1]], axis=1)
    n_cov = foamNoise3D(X/1.2, 72)
    n_lace = foamNoise3D(X/0.55 + np.array([1.7,0.3,-2.1]), 73)
    n_lace2 = foamNoise3D(X/0.55 + np.array([3.1,1.7,5.3]), 74)
    n_thick = foamNoise3D(X/1.4, 75)
    n_thick2 = np.clip(0.5 + (n_lace2-0.5)*0.9,0,1)
    A_t = np.clip((max(Ft,0.0)/0.008)**0.33,0,1); A_r = np.clip(Fr/0.0025,0,1)
    w = 0.10
    covN = 0.30*n_cov
    def smoothstep(a,b,x):
        t = np.clip((x-a)/np.maximum(b-a,1e-6),0,1); return t*t*(3-2*t)
    covScoreT = foamBellUniform(covN + 0.70*n_lace, 0.220)
    covScoreR = foamBellUniform(covN + 0.70*n_lace2, 0.220)
    c_t = smoothstep(1-A_t-w,1-A_t+w,covScoreT)*smoothstep(0,0.08,A_t)
    c_r = smoothstep(1-A_r-w,1-A_r+w,covScoreR)*smoothstep(0,0.08,A_r)
    d_t_eff = (Ft/0.65)*c_t*(0.55+0.90*n_thick)
    d_r_eff = (Fr/0.75)*c_r*(0.55+0.90*n_thick2)
    a_s = 5e-4
    a_t = np.clip(a_s*np.exp(0.25*(n_lace-0.5)),1e-4,4e-3)
    a_r = np.maximum(0.55*a_t,1e-4)
    # vectorize per pixel (small enough loop over unique? do loop 20k subset for speed)
    R_t=np.zeros((N,3)); T_t=np.zeros((N,3)); R_r=np.zeros((N,3)); T_r=np.zeros((N,3))
    idx = np.arange(0,N,max(1,N//10000))
    for i in idx:
        R_t[i],T_t[i] = km(d_t_eff[i],a_t[i],0.65,age,4.0,np.zeros(3))
        R_r[i],T_r[i] = km(d_r_eff[i],a_r[i],0.75,age,4.0,np.zeros(3))
    Ttot = T_t[idx]*T_r[idx]
    alpha = 1 - Ttot.mean(axis=1)
    outCover = np.clip(c_t[idx]*A_t + c_r[idx]*A_r,0,1)
    # effective optical reflectance blue/red ratio weighted by coverage
    Rtot = R_t[idx] + T_t[idx]*R_r[idx]
    b_ratio = (Rtot[:,2].mean())/(Rtot[:,0].mean()+1e-12)
    return {
        'alpha_mean': float(alpha.mean()), 'alpha_med': float(np.median(alpha)),
        'partial_frac': float(((alpha>0.05)&(alpha<0.95)).mean()),
        'opaque_frac': float((alpha>=0.95).mean()), 'trans_frac': float((alpha<=0.05).mean()),
        'outCover_mean': float(outCover.mean()),
        'b_ratio': float(b_ratio),
        'R_mean': Rtot.mean(axis=0).tolist(),
    }

if __name__ == '__main__':
    print('--- Ft monotonic series (Fr=0, fresh) ---')
    alphas=[]
    for Ft in [0.0005,0.001,0.002,0.004,0.008]:
        r = eval_patch(Ft, 0.0, 0.0, N=30000)
        alphas.append(r['alpha_mean'])
        print(Ft, r)
    print('alpha diffs', np.diff(alphas))
    print('--- fresh vs aged 300s thick 0.008 ---')
    rf = eval_patch(0.008, 0.0, 0.0, N=30000)
    ra = eval_patch(0.008, 0.0, 300.0, N=30000)
    print('fresh', rf, 'aged', ra)
    print('b/r drop frac', 1 - ra['b_ratio']/rf['b_ratio'])
    print('--- layered thick 0.006 + raft 0.0015 ---')
    rl = eval_patch(0.006, 0.0015, 120.0, N=30000)
    print(rl)
