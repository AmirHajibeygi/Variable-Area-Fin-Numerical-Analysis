from random import uniform as uni
import threading
import time
from flask import Flask, jsonify, request, Response

#Bessel Function Implementations
def I0(x,terms=20,tolerance=1e-50):
    if terms < 1:
        return 0
      
    if x == 0:
        return 1
    result=1
    fm=1
    power=1
    
    for m in range(1, terms):
        fm *= (m*m)
        power *= (x/2)**2
        term = power/fm
        result +=term
        
        if abs(term) < tolerance:
            break
    return result

def I1(x,terms=20,tolerance=1e-50):
    if terms < 1:
        return 0
    fm=1
    fm1=1
    power=x/2
    result =x/2
    
    for m in range(1,terms):
        fm *=m
        fm1 *=(m+1)
        power *= (x/2)**2
        term = power/(fm*fm1)
        result +=term
        
        if abs(term) < tolerance:
            break
    return result

#Polynomial Root Finding
def find_roots(coeffs):
    def normalize(coeffs):
        maxcoeff = max(abs(c) for c in coeffs) if coeffs else 0
        if maxcoeff ==0:
            return coeffs, 1

        scalepower = 0
        if maxcoeff < 1e-20:
            while maxcoeff < 1e-10 and scalepower < 30:
                scalepower +=1
                maxcoeff *= 10
        elif maxcoeff > 1e10:
            while maxcoeff > 1e10 and scalepower > -30:
                scalepower -=1
                maxcoeff /= 10

        if scalepower !=0:
            return [c * (10 ** scalepower) for c in coeffs], scalepower
        return coeffs, 0

    def Horner(coeffs,x):
        result=0
        for coeff in reversed(coeffs):
            result = result*x +coeff
        return result

    def evalpolycomplex(coeffs,xr,xi):
        pr=coeffs[-1]
        pi=0
        
        for coeff in reversed(coeffs[:-1]):
            npr=pr*xr -pi*xi
            npi=pr*xi +pi*xr
            pr=npr+coeff
            pi=npi
        return pr, pi

    def derivative(coeffs):
        return [coeffs[i]*i for i in range(1,len(coeffs))]

    def real_root(coeffs, x0,max_iter=50,tol=1e-15):
        x=x0
        d=derivative(coeffs)
        
        for _ in range(max_iter):
            fx=Horner(coeffs, x)
            fpx=Horner(d, x)
            if abs(fpx) < 1e-100:
                break
            dx=fx/fpx
            nx=x-dx
            
            if abs(dx) < tol:
                return nx
            x=nx
        return x

    def qf(coeffs, r0,s0, max_iter=100,tol=1e-14):
        n=len(coeffs)-1
        r=r0
        s=s0
        
        for _ in range(max_iter):
            b =[0]*(n+1)
            c =[0]*(n+1)
            b[n] =coeffs[n]
            b[n - 1] =coeffs[n-1] +r*b[n]
            c[n] =b[n]
            c[n-1] =b[n-1] +r*c[n]
            
            for i in range(n - 2, -1, -1):
                b[i]=coeffs[i] + r*b[i+1] +s*b[i+2]
                c[i]=b[i]+r*c[i+1]+ s*c[i+2]
            det = c[2]*c[2] -c[1]*c[3]
            
            if abs(det) <1e-100:
                r +=0.01
                s +=0.01
                continue
            dr =((-b[1]*c[2]) +(b[0]*c[3])) /det
            ds =((-b[0]*c[2]) +(b[1]*c[1])) /det
            r +=dr
            s +=ds
            
            if abs(dr) <tol and abs(ds) <tol:
                break
        return r, s, b

    def fqr(r,s):
        delta = (r**2) +4*s
        if delta >= 0:
            sdelta = delta **0.5
            return [(((r+sdelta) /2),0), (((r-sdelta)/2),0)]
        else:
            sdelta = (-delta)**0.5
            return [(r/2, sdelta/2), (r/2, -sdelta/2)]

    def sqd(a,b,c):
        if a ==0:
            if b ==0:
                return []
            return [((-c)/b,0)]
        delta =(b**2) -4*a*c
        if delta >=0:
            sdelta= delta**0.5
            if b >=0:
                root1 =(-b-sdelta)/(2*a)
                root2=(2*c)/(-b-sdelta)
            else:
                root1 =(2*c)/(-b+sdelta)
                root2=(-b+sdelta)/(2*a)
            return [(root1,0), (root2,0)]
        else:
            sdelta = (-delta)**0.5
            return [((-b)/(2*a), sdelta/(2 * a)), ((-b)/(2*a), -sdelta/(2*a))]

    def rra(coeffs):
        roots=[]
        searchpoints=[0.1 * i for i in range(-20,21)]
        n = len(coeffs)
        
        if n>1 and coeffs[-1] !=0 and coeffs[-2] !=0:
            estimate =(-coeffs[-2])/coeffs[-1]
            searchpoints.extend([estimate-1, estimate, estimate+1])
            
        for x0 in searchpoints:
            try:
                root = real_root(coeffs,x0)
                
                if any(abs(root-er) <1e-8 for er in roots):
                    continue
                fx = Horner(coeffs,root)
                
                if abs(fx) <1e-8:
                    roots.append(root)
            except Exception:
                pass
        return roots

    ncoeffs, _ =normalize(coeffs)
    real_roots =rra(ncoeffs)
    current=ncoeffs[:]
    all_roots =[]

    #real roots
    for root in real_roots:
        all_roots.append((root,0))
        n =len(current)-1
        newc =[0]*n
        newc[-1] =current[-1]
        for i in range(n-2,-1,-1):
            newc[i] =current[i+1] +newc[i+1]*root
        current = newc

    #remaining roots
    guesses = [(0.1, 0.1), (0.5, 0.5), (1, 1), (2, 2),(-0.1, 0.1), (-1, 1), (0.1, -0.1), (0.01, 0.01)]
    roots_expected =len(ncoeffs)-1

    while len(current) >3 and len(all_roots) <roots_expected:
        deg=len(current)-1
        best=None
        best_err =float("inf")

        for r0, s0 in guesses:
            try:
                r,s,b =qf(current,r0,s0,max_iter=250,tol=1e-12)
                quad = fqr(r, s)
                err = 0.0
                
                for rr, ii in quad:
                    if abs(ii) <1e-12:
                        err +=abs(Horner(current, rr))
                    else:
                        pr, pi = evalpolycomplex(current,rr,ii)
                        err += ((pr **2) +(pi**2))**0.5
                        
                if err <best_err:
                    best_err =err
                    best = (r,s, b)
            except Exception:
                pass

        if best and best_err <1e-6:
            r, s, b = best
            for rr, ii in fqr(r,s):
                all_roots.append((rr,ii))
            current =b[2:(deg + 1)]
            current, _ =normalize(current)
        else:
            break

    # Handle remaining low-degree polynomials
    if len(current) == 3:
        a, b_coeff, c = current[2],current[1],current[0]
        all_roots.extend(sqd(a, b_coeff, c))
    elif len(current) == 2:
        all_roots.append((-current[0] / current[1], 0))
    return all_roots

##Calculate polynomial coefficients
def I0_coeffs(C,L,term=20):
    
    if term < 1:
        return []
    maxdegree= 2*(term-1)
    coeffs =[0]*(maxdegree+1)
    fact = [1] * (term + 1)
    
    for i in range(1, term+1):
        fact[i]=fact[i-1]*i
    C2=C/2
    C2p= [1]*term
    for m in range(1,term):
        C2p[m] = C2p[m-1] *(C2**2)
        
    Lp = [1]*(maxdegree+1)
    
    for i in range(1, maxdegree+1):
        Lp[i]=Lp[i-1]*L

    for m in range(term):
        mfactor = C2p[m]/(fact[m]*fact[m])
        p = 2*m
        binom=1
        for k in range(p+1):
            coeff = mfactor*binom*Lp[p - k]
            if k%2 ==1:
                coeff=-coeff
            coeffs[k]+=coeff
            if k<p:
                binom= (binom*(p-k))/(k+1)
    return coeffs

#Physical Model Functions
def temp(x,T_inf,A,C,L,term=20):
    return T_inf +A*I0(C*(L-x),terms=term)

def flux(x,K_AL,C,A,L,term=20):
    return K_AL*C*A*I1(C*(L-x),terms=term)

def temp_location(T_target,T_inf,A,C,L,term=20):

    poly=I0_coeffs(C,L,term)
    poly = [c*A for c in poly]
    poly[0] += T_inf-T_target
    roots = find_roots(poly)
    phys = []
    for rr, ii in roots:
        if abs(ii) <1e-12 and 0 <=rr<= L:
            val=0
            for i, c in enumerate(poly):
                val +=c*(rr**i)
            if abs(val) < 1e-6:
                phys.append((rr,abs(val)))
    if not phys:
        return None
    return min(phys,key=lambda t: t[1])[0]

#Cubic Spline
class CubicSpline:
    
    def __init__(self,x_data,y_data):
        n = len(x_data)
        if n !=len(y_data) or n<2:
            raise ValueError("Invalid input data")
        self.x= x_data[:]
        self.y= y_data[:]
        self.n= n
        self.a= y_data[:]
        h =[x_data[i+1]-x_data[i] for i in range(n - 1)]
        
        for i in range(len(h)):
            if h[i] <= 0:
                raise ValueError("Spline x_data must be strictly increasing")

        alpha =[0]*n
        beta = [0]*n
        alpha[0]=1
        beta[0]=0
        alpha[n-1]=1
        beta[n-1]=0

        for i in range(1,n-1):
            alpha[i] =2*(h[i-1]+h[i])
            beta[i] =3*(((self.a[i+ 1] -self.a[i])/h[i]) -((self.a[i]-self.a[i-1])/h[i-1]))

        c_prime=[0]*n
        d_prime=[0]*n
        c_prime[0]=0
        d_prime[0]=beta[0]/alpha[0]
        
        for i in range(1,n):
            m = alpha[i]-((h[i-1] if i <n-1 else 1) *c_prime[i-1])
            
            if abs(m) < 1e-30:
                raise ValueError("Spline solver became singular")
              
            c_prime[i] = (h[i] if i <n-1 else 0)/m
            d_prime[i] = (beta[i] - (h[i-1] if i <n-1 else 1)*d_prime[i-1])/m

        self.c = [0]*n
        self.c[n-1] = d_prime[n-1]
        
        for i in range(n-2,-1,-1):
            self.c[i] = d_prime[i] -c_prime[i]*self.c[i+1]

        self.b = [0]*(n-1)
        self.d = [0]*(n-1)
        
        for i in range(n-1):
            self.b[i] = ((self.a[i+1] -self.a[i]) /h[i]) -h[i]*(2*self.c[i] +self.c[i+1])/3
            self.d[i] = (self.c[i+1] -self.c[i]) /(3*h[i])

    def _interval(self, x):
        """Find interval index for given x using binary search"""
        if x <= self.x[0]:
            return 0
        if x >= self.x[-1]:
            return self.n - 2
        low, high = 0, self.n - 1
        while high - low > 1:
            mid = (low + high) // 2
            if x < self.x[mid]:
                high = mid
            else:
                low = mid
        return low

    def evaluate(self,x):
        i = self._interval(x)
        dx =x-self.x[i]
        return self.a[i] +self.b[i]*dx +self.c[i]*(dx**2) +self.d[i]*(dx**3)

    def derivative(self, x):
        i = self._interval(x)
        dx = x - self.x[i]
        return self.b[i] + 2*self.c[i]*dx +3*self.d[i]*(dx**2)

#Heat Flux Calculator
class HeatFluxCalculator(CubicSpline):
    
    def __init__(self,x_data,T_data,k):
        if len(x_data) !=len(T_data) or len(x_data)<2:
            raise ValueError("Bad data")
          
        self.original_indices = list(range(len(x_data)))
        self.original_indices.sort(key=lambda i: x_data[i])
        sx = [x_data[i] for i in self.original_indices]
        sT = [T_data[i] for i in self.original_indices]
        super().__init__(sx, sT)
        self.k = float(k)
        self.n = len(x_data)
        self.x_sorted = sx
        self.T_sorted = sT

    def calculate_heat_flux(self):
        sorted_q = [0] * self.n
        for i in range(self.n):
            dTdx = self.derivative(self.x_sorted[i])
            sorted_q[i] = -self.k * dTdx
        q = [0] * self.n
        for i, idx in enumerate(self.original_indices):
            q[idx] = sorted_q[i]
        return q

    def calculate_all(self):
        q = self.calculate_heat_flux()
        x0 = [0] * self.n
        T0 = [0] * self.n
        
        for i, idx in enumerate(self.original_indices):
            x0[idx] = self.x_sorted[i]
            T0[idx] = self.T_sorted[i]
        return x0, T0, q

#Generate random numbers
def generate_random_numbers(a,b,n=10):
    return [uni(a,b) for _ in range(n)]

def temp_locations(T_target_values,T_inf,A,C,L,term=20):
    results=[]
    
    for T_target in T_target_values:
        x_location =temp_location(T_target,T_inf,A,C,L,term)
        
        if x_location is not None:
            actual_temp =temp(x_location,T_inf,A,C,L,term)
            error =abs(actual_temp-T_target)
            results.append((T_target,x_location,True,error))
        else:
            results.append((T_target, None, False, None))
    return results

def table(x_data,T_data):
    sorted_data=sorted(zip(x_data,T_data), key=lambda item:item[0])
    x_sorted = [item[0] for item in sorted_data]
    T_sorted = [item[1] for item in sorted_data]
    return x_sorted, T_sorted

def _dedupe_strictly_increasing(xs,ys,eps=1e-12):
    pairs = sorted(zip(xs,ys), key=lambda t: t[0])
    outx, outy = [], []
    last = None
    for x, y in pairs:
        if last is None or x > last + eps:
            outx.append(float(x))
            outy.append(float(y))
            last =float(x)
    return outx, outy

def _fallback_points_from_profile(profile,max_points=80):
    xs = profile["x"]
    Ts = profile["T"]
    if not xs or len(xs) < 4:
        raise ValueError("Profile has too few points for fallback.")
    step = max(1, len(xs) // max_points)
    x_data = xs[::step]
    T_data = Ts[::step]
    return _dedupe_strictly_increasing(x_data, T_data)


#WEB
app = Flask(__name__)

_state_lock = threading.Lock()
_config_lock = threading.Lock()

latest_state = {
    "version": 0,
    "profile": None,
    "analysis": None,
    "convergence": {"status": "idle", "progress": 0.0},
    "error": None,
    "config": {
        "K_AL": 205.0,
        "T_b": 85.0,
        "T_inf": 25.0,
        "h": 25.0,
        "L": 0.15,
        "alpha": 0.25,
        "term": 21,
        "n_points": 200,
        "n_targets": 30,
        "version": 0
    }
}

_sim_config = dict(latest_state["config"])
_state_version = 0

def _bump_version():
    global _state_version
    _state_version += 1
    return _state_version

def compute_fin_params_web(K_AL, T_b, T_inf, h, L, alpha, term):
    b = alpha * L / 2.0
    if b <= 1e-15:
        b = 1e-15
    C = (2.0 * h / (b * K_AL)) ** 0.5
    denom = I0(C * L, terms=int(term))
    if abs(denom) < 1e-15:
        denom = 1e-15
    A = (T_b - T_inf) / denom
    return b, C, A

def compute_profile_web(cfg):
    K_AL = float(cfg["K_AL"])
    T_b = float(cfg["T_b"])
    T_inf = float(cfg["T_inf"])
    h = float(cfg["h"])
    L = float(cfg["L"])
    alpha = float(cfg["alpha"])
    term = int(cfg["term"])
    npts = 200

    b, C, A = compute_fin_params_web(K_AL, T_b, T_inf, h, L, alpha, term)

    n = max(20, min(2000, npts))
    xs = [L * i / (n - 1) for i in range(n)]
    Ts = [temp(x, T_inf, A, C, L, term) for x in xs]

    return {
        "params": {
            "K_AL": K_AL, "T_b": T_b, "T_inf": T_inf, "h": h,
            "L": L, "alpha": alpha, "term": term, "n_points": n
        },
        "constants": {"b": b, "C": C, "A": A},
        "x": xs,
        "T": Ts,
        "T_min": float(min(Ts)),
        "T_max": float(max(Ts)),
        "T_base": float(Ts[0]),
        "T_tip": float(Ts[-1])
    }

def compute_full_analysis(cfg, profile):
    K_AL = float(cfg["K_AL"])
    T_b = float(cfg["T_b"])
    T_inf = float(cfg["T_inf"])
    h = float(cfg["h"])
    L = float(cfg["L"])
    term = int(cfg["term"])
    n_targets = int(cfg.get("n_targets", 30))

    b, C, A = profile["constants"]["b"], profile["constants"]["C"], profile["constants"]["A"]

    tip_temp = temp(L - 1e-10, T_inf, A, C, L, term)
    T_targets = generate_random_numbers(tip_temp, T_b, max(1, min(200, n_targets)))

    locs = temp_locations(T_targets, T_inf, A, C, L, term)
    valid = [t for t in locs if t[2] and (t[1] is not None)]
    valid.sort(key=lambda item: item[1])

    x_data = [item[1] for item in valid]
    T_data = [item[0] for item in valid]

    target_abs_errors = []
    target_rel_errors = []
    for T_target, x_loc, success, error in locs:
        if success and error is not None and T_target != 0:
            target_abs_errors.append(error)
            target_rel_errors.append((error / T_target) * 100)
    
    target_errors = {
        "avg_abs": float(sum(target_abs_errors) / len(target_abs_errors)) if target_abs_errors else 0.0,
        "avg_rel_percent": float(sum(target_rel_errors) / len(target_rel_errors)) if target_rel_errors else 0.0
    }

    used_fallback = False
    if len(x_data) < 4:
        used_fallback = True
        x_sort, T_sort = _fallback_points_from_profile(profile, max_points=80)
    else:
        x_sort, T_sort = table(x_data, T_data)
        x_sort, T_sort = _dedupe_strictly_increasing(x_sort, T_sort)
        if len(x_sort) < 4:
            used_fallback = True
            x_sort, T_sort = _fallback_points_from_profile(profile, max_points=80)

    spline_temp = CubicSpline(x_sort, T_sort)
    test_points = generate_random_numbers(min(x_sort), max(x_sort), 10)
    temp_errors = []
    for x_target in test_points:
        T_interp = spline_temp.evaluate(x_target)
        T_exact = temp(x_target, T_inf, A, C, L, term)
        abs_err = abs(T_interp - T_exact)
        rel_err = (abs_err / abs(T_exact)) * 100 if T_exact != 0 else 0
        temp_errors.append((x_target, T_interp, T_exact, abs_err, rel_err))

    avg_abs_temp = sum(e[3] for e in temp_errors) / len(temp_errors) if temp_errors else 0.0
    avg_rel_temp = sum(e[4] for e in temp_errors) / len(temp_errors) if temp_errors else 0.0

    hf_calc = HeatFluxCalculator(x_sort, T_sort, K_AL)
    x_orig, T_orig, q_interp = hf_calc.calculate_all()
    q_exact = [flux(x, K_AL, C, A, L, term) for x in x_orig]

    flux_errors = []
    for i in range(len(x_orig)):
        abs_err = abs(q_interp[i] - q_exact[i])
        rel_err = (abs_err / abs(q_exact[i])) * 100 if q_exact[i] != 0 else 0
        flux_errors.append((x_orig[i], T_orig[i], q_interp[i], q_exact[i], abs_err, rel_err))

    avg_abs_flux = sum(e[4] for e in flux_errors) / len(flux_errors) if flux_errors else 0.0
    avg_rel_flux = sum(e[5] for e in flux_errors) / len(flux_errors) if flux_errors else 0.0

    spline_flux = CubicSpline(x_orig, q_interp)
    test_points_flux = generate_random_numbers(min(x_orig), max(x_orig), 10)
    flux_interp_errors = []
    for x_test in test_points_flux:
        q_spline = spline_flux.evaluate(x_test)
        q_ex = flux(x_test, K_AL, C, A, L, term)
        abs_err = abs(q_spline - q_ex)
        rel_err = (abs_err / abs(q_ex)) * 100 if q_ex != 0 else 0
        flux_interp_errors.append((x_test, q_spline, q_ex, abs_err, rel_err))

    avg_abs_interp = sum(e[3] for e in flux_interp_errors) / len(flux_interp_errors) if flux_interp_errors else 0.0
    avg_rel_interp = sum(e[4] for e in flux_interp_errors) / len(flux_interp_errors) if flux_interp_errors else 0.0

    locs_compact = []
    for (Tt, xloc, ok, err) in locs[:120]:
        locs_compact.append({
            "T_target": float(Tt),
            "x": None if xloc is None else float(xloc),
            "ok": bool(ok),
            "err": None if err is None else float(err)
        })

    # temperature interpolation results table
    temp_interp_table = [
        {
            "x": float(temp_errors[i][0]),
            "T_interp": float(temp_errors[i][1]),
            "T_exact": float(temp_errors[i][2]),
            "abs_err": float(temp_errors[i][3]),
            "rel_err_percent": float(temp_errors[i][4])
        }
        for i in range(min(60, len(temp_errors)))
    ]

    # heat flux interpolation results table
    flux_interp_table = [
        {
            "x": float(flux_interp_errors[i][0]),
            "q_interp": float(flux_interp_errors[i][1]),
            "q_exact": float(flux_interp_errors[i][2]),
            "abs_err": float(flux_interp_errors[i][3]),
            "rel_err_percent": float(flux_interp_errors[i][4])
        }
        for i in range(min(60, len(flux_interp_errors)))
    ]

    return {
        "used_fallback_points": used_fallback,
        "tip_temp": float(tip_temp),
        "targets_count": int(len(T_targets)),
        "locations": locs_compact,
        "target_errors": target_errors, 
        "spline_temp_errors": {"avg_abs": float(avg_abs_temp), "avg_rel_percent": float(avg_rel_temp)},
        "flux_errors": {"avg_abs": float(avg_abs_flux), "avg_rel_percent": float(avg_rel_flux)},
        "flux_interp_errors": {"avg_abs": float(avg_abs_interp), "avg_rel_percent": float(avg_rel_interp)},
        "sample_flux_table": [
            {
                "x": float(x_orig[i]),
                "T": float(T_orig[i]),
                "q_spline": float(q_interp[i]),
                "q_exact": float(q_exact[i]),
                "abs_err": float(flux_errors[i][4]),
                "rel_err_percent": float(flux_errors[i][5]),
            }
            for i in range(min(60, len(x_orig)))
        ],
        "temp_interp_table": temp_interp_table,
        "flux_interp_table": flux_interp_table
    }

def _get_sim_config():
    with _config_lock:
        return dict(_sim_config)

def _set_sim_config(new_cfg: dict):
    with _config_lock:
        for k in _sim_config.keys():
            if k in new_cfg and k != "n_points":  
                _sim_config[k] = new_cfg[k]

        _sim_config["term"] = int(max(5, min(80, int(_sim_config["term"]))))
        _sim_config["n_targets"] = int(max(1, min(200, int(_sim_config.get("n_targets", 30)))))
        _sim_config["L"] = float(max(1e-6, float(_sim_config["L"])))
        _sim_config["alpha"] = float(max(1e-12, float(_sim_config["alpha"])))
        _sim_config["K_AL"] = float(max(1e-9, float(_sim_config["K_AL"])))
        _sim_config["h"] = float(max(0.0, float(_sim_config["h"])))
        _sim_config["version"] = int(_sim_config.get("version", 0)) + 1
        return _sim_config["version"]

def simulation_loop():
    last_ver = -1
    while True:
        cfg = _get_sim_config()
        ver = int(cfg.get("version", 0))
        try:
            if ver != last_ver:
                with _state_lock:
                    latest_state["convergence"] = {"status": "recompute", "progress": 0.1}
                    latest_state["error"] = None

                prof = compute_profile_web(cfg)

                with _state_lock:
                    latest_state["profile"] = prof
                    latest_state["analysis"] = None
                    latest_state["config"] = dict(cfg)
                    latest_state["convergence"] = {"status": "recompute", "progress": 0.5}
                    latest_state["version"] = _bump_version()

                analysis = compute_full_analysis(cfg, prof)

                with _state_lock:
                    latest_state["analysis"] = analysis
                    latest_state["config"] = dict(cfg)
                    latest_state["version"] = _bump_version()
                    latest_state["convergence"] = {"status": "ready", "progress": 1.0}

                last_ver = ver

        except Exception as e:
            with _state_lock:
                latest_state["convergence"] = {"status": "error", "progress": 0.0}
                latest_state["error"] = str(e)

        time.sleep(0.2)

@app.route("/state")
def state():
    """API endpoint to get current state"""
    with _state_lock:
        return jsonify(latest_state)

@app.route("/config", methods=["GET", "POST"])
def config():
    """API endpoint to get or update configuration"""
    if request.method == "GET":
        return jsonify(_get_sim_config())

    data = request.get_json(silent=True) or {}
    allowed = {"K_AL", "T_b", "T_inf", "h", "L", "alpha", "term", "n_targets"}

    new_cfg = {}
    for k in allowed:
        if k in data:
            try:
                new_cfg[k] = float(data[k]) if k not in ("term", "n_targets") else int(data[k])
            except Exception:
                pass

    if "L" in new_cfg and float(new_cfg["L"]) <= 0:
        return jsonify({"ok": False, "error": "L must be > 0"}), 400

    ver = _set_sim_config(new_cfg)
    with _state_lock:
        latest_state["config"] = dict(_get_sim_config())
    return jsonify({"ok": True, "version": ver})

#HTML
INDEX_HTML = r"""
<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width,initial-scale=1"/>
<title>Plate Fin - 3D Shape + Temperature Distribution</title>
<style>
  :root{
    --bg:#0b0b0b; --panel:#101010; --border:#2b2b2b; --text:#eee; --muted:rgba(238,238,238,.75);
    --mono: ui-monospace, Menlo, Consolas, "Courier New", monospace;
    --sans: ui-sans-serif, system-ui, -apple-system, Segoe UI, Roboto, Helvetica, Arial;
  }
  body{margin:0;background:var(--bg);color:var(--text);font-family:var(--sans);}
  .wrap{padding:12px;display:grid;gap:12px;}
  .top{display:flex;justify-content:space-between;align-items:baseline;gap:10px;flex-wrap:wrap;}
  h2{margin:0;font-size:16px;}
  .small{font-size:11px;color:var(--muted);}
  .grid{display:grid;grid-template-columns:1.6fr 1fr;gap:12px;}
  .card{background:var(--panel);border:1px solid var(--border);border-radius:8px;padding:8px;}
  #view{height:500px;border-radius:8px;overflow:hidden;border:1px solid var(--border);background:#0f0f0f; touch-action:none;}
  .row{display:grid;grid-template-columns:90px 1fr;gap:6px;align-items:center;margin-bottom:4px;}
  input[type="number"]{width:100%;padding:5px;border-radius:6px;border:1px solid #444;background:#0f0f0f;color:var(--text);font-size:12px;}
  .btn{padding:5px 8px;border-radius:8px;border:1px solid #444;background:#1a1a1a;color:var(--text);cursor:pointer;font-size:12px;}
  .btn:hover{filter:brightness(1.05);}
  .flex{display:flex;justify-content:space-between;align-items:center;gap:6px;}
  .mono{font-family:var(--mono);font-size:11px;line-height:1.4;color:rgba(238,238,238,.9);}
  .tablesRow{display:grid;grid-template-columns:1fr;gap:8px;align-items:start;}
  .tableBox{max-height:220px;overflow:auto;border-radius:6px;border:1px solid var(--border);}
  /* Table styling for better column separation */
  table{width:100%;border-collapse:separate;border-spacing:0;font-size:10px;}
  th, td{padding:3px 5px;text-align:left;border-bottom:1px solid #2b2b2b;white-space:nowrap;}
  th{background:#1a1a1a;position:sticky;top:0;font-weight:bold;color:#eee;border-right:1px solid #444;}
  td{border-right:1px solid #333;padding:3px 6px;}
  /* Remove border from last column */
  th:last-child, td:last-child{border-right:none;}
  /* Column width adjustments */
  table th:nth-child(1), table td:nth-child(1){min-width:75px;padding-left:6px;}
  table th:nth-child(2), table td:nth-child(2){min-width:80px;}
  table th:nth-child(3), table td:nth-child(3){min-width:85px;}
  table th:nth-child(4), table td:nth-child(4){min-width:85px;}
  table th:nth-child(5), table td:nth-child(5){min-width:65px;padding-right:6px;}
  /* Scroll container for parameters */
  .scroll-container{max-height:340px;overflow-y:auto;padding-right:4px;}
  .scroll-container::-webkit-scrollbar{width:6px;}
  .scroll-container::-webkit-scrollbar-track{background:#1a1a1a;border-radius:3px;}
  .scroll-container::-webkit-scrollbar-thumb{background:#444;border-radius:3px;}
  @media (max-width: 1050px){
    .grid{grid-template-columns:1fr;}
    #view{height:400px;}
    .tablesRow{grid-template-columns:1fr;gap:6px;}
    .tableBox{max-height:200px;}
    h2{font-size:15px;}
    .small{font-size:10px;}
    .card{padding:6px;}
  }
</style>
</head>
<body>
<div class="wrap">
  <div class="top">
    <h2>Fin 3D Geometry + Temperature Distribution</h2>
    <div class="small">
      <span id="statusDot"></span><span id="statusText">starting...</span>
      · URL: <span class="mono" id="urlText"></span>
      · <span class="mono">drag rotate · wheel zoom · dblclick reset</span>
    </div>
  </div>

  <div class="grid">
    <!-- LEFT COLUMN - MAIN 3D VISUALIZATION -->
    <div style="display:grid;gap:10px;">
      <canvas id="view"></canvas>

      <div class="card">
        <div class="mono" id="info">
          b=-<br/>C=-<br/>A=-<br/>T_base=-<br/>T_tip=-<br/>
          <span class="pill" style="display:none;margin-top:3px;font-size:10px;">Spline fallback points</span>
        </div>
      </div>

      <div class="card">
        <div class="mono">
          <b style="font-size:12px;">Accuracy of Methods</b><br/>
          <span id="errTarget">T_target avg abs=-, avg rel=-</span><br/>
          <span id="errT">T_interp avg abs=-, avg rel=-</span><br/>
          <span id="errQ">q_numerical avg abs=-, avg rel=-</span><br/>
          <span id="errQi">q_interp avg abs=-, avg rel=-</span>
        </div>
      </div>
    </div>

    <!-- RIGHT COLUMN - PARAMETERS AND TABLES -->
    <div style="display:grid;gap:10px;">
      <div class="card" style="padding:6px;">
        <div class="flex" style="margin-bottom:6px;">
          <b style="font-size:12px;">Parameters</b>
          <button class="btn" id="applyBtn" style="padding:4px 6px;font-size:11px;">Apply</button>
        </div>

        <div class="scroll-container">
          <div class="row"><label style="font-size:11px;">L (m)</label><input id="L" type="number" step="0.001" min="0.01" max="2.0" value="0.12"/></div>
          <div class="row"><label style="font-size:11px;">alpha</label><input id="alpha" type="number" step="0.001" min="0.0000001" max="1.0" value="0.25"/></div>
          <div class="row"><label style="font-size:11px;">T_b (°C)</label><input id="Tb" type="number" step="0.1" value="85"/></div>
          <div class="row"><label style="font-size:11px;">T_inf (°C)</label><input id="Tinf" type="number" step="0.1" value="25"/></div>
          <div class="row"><label style="font-size:11px;">h (W/m²K)</label><input id="h" type="number" step="0.1" value="25"/></div>
          <div class="row"><label style="font-size:11px;">k (W/mK)</label><input id="k" type="number" step="1" value="205"/></div>
          <div class="row"><label style="font-size:11px;">terms</label><input id="term" type="number" step="1" min="5" max="80" value="21"/></div>
          <div class="row"><label style="font-size:11px;">n_targets</label><input id="ntargets" type="number" step="1" min="1" max="200" value="30"/></div>
        </div>

        <div class="small" id="applyMsg" style="margin-top:4px;font-size:10px;">Press Apply to recompute. (n_points is fixed at 200)</div>
      </div>

      <div class="tablesRow">
        <div class="card" style="padding:6px;">
          <b style="font-size:11px;">Temperature-Location Results</b>
          <div class="small tableBox" style="margin-top:4px;">
            <table>
              <thead>
                <tr>
                  <th>T_target (°C)</th>
                  <th>x (m)</th>
                  <th>error</th>
                  <th>rel_error (%)</th>
                </tr>
              </thead>
              <tbody id="locTable"></tbody>
            </table>
          </div>
        </div>

        <div class="card" style="padding:6px;">
          <b style="font-size:11px;">Heat Flux Results (Numerical Derivative)</b>
          <div class="small tableBox" style="margin-top:4px;">
            <table>
              <thead>
                <tr>
                  <th>x (m)</th>
                  <th>T (°C)</th>
                  <th>q_numerical</th>
                  <th>q_exact</th>
                  <th>rel%</th>
                </tr>
              </thead>
              <tbody id="fluxTable"></tbody>
            </table>
          </div>
        </div>
      </div>

      <div class="tablesRow">
        <div class="card" style="padding:6px;">
          <b style="font-size:11px;">Temperature Interpolation Results</b>
          <div class="small tableBox" style="margin-top:4px;">
            <table>
              <thead>
                <tr>
                  <th>x</th>
                  <th>T_interp</th>
                  <th>T_exact</th>
                  <th>abs_err</th>
                  <th>rel%</th>
                </tr>
              </thead>
              <tbody id="tempInterpTable"></tbody>
            </table>
          </div>
        </div>

        <div class="card" style="padding:6px;">
          <b style="font-size:11px;">Heat Flux Interpolation Results</b>
          <div class="small tableBox" style="margin-top:4px;">
            <table>
              <thead>
                <tr>
                  <th>x</th>
                  <th>q_interp</th>
                  <th>q_exact</th>
                  <th>abs_err</th>
                  <th>rel%</th>
                </tr>
              </thead>
              <tbody id="fluxInterpTable"></tbody>
            </table>
          </div>
        </div>
      </div>
    </div>
  </div>
</div>

<script>
  document.getElementById("urlText").textContent = location.href;

  function clamp01(x){ return Math.min(1, Math.max(0, x)); }
  function turbo(t){
    t = clamp01(t);
    const r = clamp01(0.13572138 + 4.61539260*t - 42.66032258*t**2 + 132.13108234*t**3 - 152.94239396*t**4 + 59.28637943*t**5);
    const g = clamp01(0.09140261 + 2.19418839*t + 4.84296658*t**2 - 14.18503333*t**3 + 4.27729857*t**4 + 2.82956604*t**5);
    const b = clamp01(0.10667330 + 12.64194608*t - 60.58204836*t**2 + 110.36276771*t**3 - 89.90310912*t**4 + 27.34824973*t**5);
    return [r,g,b];
  }
  function rgb(r,g,b){ return `rgb(${r|0},${g|0},${b|0})`; }
  function colorFor(v, vmin, vmax){
    const t = (v - vmin) / (vmax - vmin + 1e-12);
    return turbo(t);
  }

  const canvas = document.getElementById("view");
  const ctx = canvas.getContext("2d");

  function resize(){
    const rect = canvas.getBoundingClientRect();
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    canvas.width = Math.floor(rect.width * dpr);
    canvas.height = Math.floor(rect.height * dpr);
    ctx.setTransform(dpr,0,0,dpr,0,0);
  }
  window.addEventListener("resize", ()=>{ resize(); requestDraw(); });
  resize();

  const cam = { yaw: 0.85, pitch: -0.25, dist: 720, fov: 900 };
  function resetCam(){ cam.yaw=0.85; cam.pitch=-0.25; cam.dist=720; }

  let dragging=false, lastX=0, lastY=0;
  function pointerXY(e){
    const r = canvas.getBoundingClientRect();
    return {x: e.clientX - r.left, y: e.clientY - r.top};
  }

  canvas.addEventListener("pointerdown", (e)=>{
    dragging=true;
    canvas.setPointerCapture(e.pointerId);
    const p=pointerXY(e); lastX=p.x; lastY=p.y;
  });
  canvas.addEventListener("pointermove", (e)=>{
    if(!dragging) return;
    const p=pointerXY(e);
    const dx=p.x-lastX, dy=p.y-lastY;
    lastX=p.x; lastY=p.y;
    cam.yaw += dx*0.0065;
    cam.pitch += dy*0.0065;
    cam.pitch = Math.max(-1.25, Math.min(1.10, cam.pitch));
    requestDraw();
  });
  canvas.addEventListener("pointerup", (e)=>{
    dragging=false;
    try{ canvas.releasePointerCapture(e.pointerId); }catch(_){}
  });
  canvas.addEventListener("pointercancel", ()=>{ dragging=false; });

  canvas.addEventListener("wheel", (e)=>{
    e.preventDefault();
    const delta = Math.sign(e.deltaY);
    cam.dist *= (delta>0 ? 1.08 : 0.92);
    cam.dist = Math.max(260, Math.min(1600, cam.dist));
    requestDraw();
  }, {passive:false});

  canvas.addEventListener("dblclick", ()=>{ resetCam(); requestDraw(); });

  const statusDot=document.getElementById("statusDot");
  const statusText=document.getElementById("statusText");
  function setStatus(ok, txt){
    statusDot.style.background = ok ? "#41d17e" : "#ff5c5c";
    statusText.textContent = txt;
  }

  const elL=document.getElementById("L");
  const elA=document.getElementById("alpha");
  const elTb=document.getElementById("Tb");
  const elTi=document.getElementById("Tinf");
  const elh=document.getElementById("h");
  const elk=document.getElementById("k");
  const elterm=document.getElementById("term");
  const elntargets=document.getElementById("ntargets");
  const elErrTarget=document.getElementById("errTarget");
  const elErrT=document.getElementById("errT");
  const elErrQ=document.getElementById("errQ");
  const elErrQi=document.getElementById("errQi");
  const locTable=document.getElementById("locTable");
  const fluxTable=document.getElementById("fluxTable");
  const tempInterpTable=document.getElementById("tempInterpTable");
  const fluxInterpTable=document.getElementById("fluxInterpTable");

  let lastVersion=-1;
  let lastProfile=null;

  let drawPending=false;
  function requestDraw(){
    if(drawPending) return;
    drawPending=true;
    requestAnimationFrame(()=>{
      drawPending=false;
      if(lastProfile) draw(lastProfile);
    });
  }

  function rotY(p,a){ const ca=Math.cos(a), sa=Math.sin(a); return {x:p.x*ca+p.z*sa, y:p.y, z:-p.x*sa+p.z*ca}; }
  function rotX(p,a){ const ca=Math.cos(a), sa=Math.sin(a); return {x:p.x, y:p.y*ca-p.z*sa, z:p.y*sa+p.z*ca}; }

  function project(p, center){
    let q = rotY(p, cam.yaw);
    q = rotX(q, cam.pitch);
    q = {x:q.x, y:q.y, z:q.z + cam.dist};
    const s = cam.fov / (cam.fov + q.z);
    return {x:center.x + q.x*s, y:center.y - q.y*s, z:q.z, s:s};
  }

  function poly2D(pts3, center){
    const pts2 = pts3.map(p=>project(p, center));
    let z=0; for(const p of pts2) z+=p.z; z/=pts2.length;
    return {pts2, z};
  }

  function fillPoly2D(pts2, fill, stroke){
    if(!pts2 || pts2.length < 3) return;
    ctx.beginPath();
    ctx.moveTo(pts2[0].x, pts2[0].y);
    for(let i=1;i<pts2.length;i++) ctx.lineTo(pts2[i].x, pts2[i].y);
    ctx.closePath();
    ctx.fillStyle=fill;
    ctx.fill();
    if(stroke){
      ctx.strokeStyle=stroke;
      ctx.lineWidth=1.25;
      ctx.stroke();
    }
  }

  function strokePath3D(path3, center){
    const p2 = path3.map(p=>project(p, center));
    if(p2.length < 2) return;
    ctx.beginPath();
    ctx.moveTo(p2[0].x,p2[0].y);
    for(let i=1;i<p2.length;i++) ctx.lineTo(p2[i].x,p2[i].y);
    ctx.stroke();
  }

  function drawTempToolbar(center, vmin, vmax, profile){
    const w = canvas.getBoundingClientRect().width;
    const h = canvas.getBoundingClientRect().height;
    
    const barH = 260;  
    const barW = 22;   
    const x = 50;      
    const y = 80;     
    
    const g = ctx.createLinearGradient(0, y + barH, 0, y);
    for(let i = 0; i <= 10; i++){
      const t = i / 10;
      const [r, gc, b] = turbo(t);
      g.addColorStop(t, `rgba(${Math.round(r * 255)}, ${Math.round(gc * 255)}, ${Math.round(b * 255)}, 1)`);
    }
    
    ctx.save();
    
    ctx.fillStyle = "rgba(20, 20, 30, 0.6)";
    ctx.strokeStyle = "rgba(255, 255, 255, 0.25)";
    ctx.lineWidth = 1.5;
    ctx.beginPath();
    ctx.roundRect(x - 10, y - 18, barW + 20, barH + 36, 5);
    ctx.fill();
    ctx.stroke();
    
    ctx.fillStyle = g;
    ctx.fillRect(x, y, barW, barH);
    ctx.strokeStyle = "rgba(255, 255, 255, 0.3)";
    ctx.lineWidth = 1.2;
    ctx.strokeRect(x, y, barW, barH);
    
    ctx.fillStyle = "rgba(255, 255, 255, 0.95)";
    ctx.font = "bold 11px 'Segoe UI', 'Arial', sans-serif";
    ctx.textAlign = "center";
    ctx.fillText("Temperature (°C)", x + barW/2, y - 22);
    
    ctx.font = "9px 'Consolas', 'Monaco', monospace";
    ctx.textAlign = "left";
    
    ctx.fillText(`${vmax.toFixed(1)}°C`, x + barW + 6, y);
    
    const temp1 = vmin + (vmax - vmin) * 0.8;
    const temp2 = vmin + (vmax - vmin) * 0.6;
    const temp3 = vmin + (vmax - vmin) * 0.4;
    const temp4 = vmin + (vmax - vmin) * 0.2;
    
    ctx.fillText(`${temp1.toFixed(1)}°C`, x + barW + 6, y + barH * 0.2);
    ctx.fillText(`${temp2.toFixed(1)}°C`, x + barW + 6, y + barH * 0.4);
    ctx.fillText(`${temp3.toFixed(1)}°C`, x + barW + 6, y + barH * 0.6);
    ctx.fillText(`${temp4.toFixed(1)}°C`, x + barW + 6, y + barH * 0.8);
    
    ctx.fillText(`${vmin.toFixed(1)}°C`, x + barW + 6, y + barH);
    
    ctx.strokeStyle = "rgba(255, 255, 255, 0.5)";
    ctx.lineWidth = 1;
    
    for(let i = 0; i <= 4; i++){
      const tickY = y + barH * (i / 4);
      
      ctx.beginPath();
      ctx.moveTo(x - 5, tickY);
      ctx.lineTo(x, tickY);
      ctx.stroke();
      
      ctx.beginPath();
      ctx.moveTo(x + barW, tickY);
      ctx.lineTo(x + barW + 5, tickY);
      ctx.stroke();
    }
    
    if (profile && profile.T_base && profile.T_tip) {
      const baseY = y + barH * (1 - (profile.T_base - vmin) / (vmax - vmin));
      const tipY = y + barH * (1 - (profile.T_tip - vmin) / (vmax - vmin));
      
      ctx.fillStyle = "rgba(0, 255, 100, 0.8)";
      ctx.beginPath();
      ctx.arc(x - 6, baseY, 3, 0, Math.PI * 2);
      ctx.fill();
      ctx.strokeStyle = "rgba(255, 255, 255, 0.6)";
      ctx.lineWidth = 1;
      ctx.stroke();
      
      ctx.fillStyle = "rgba(255, 150, 50, 0.8)";
      ctx.beginPath();
      ctx.arc(x - 6, tipY, 3, 0, Math.PI * 2);
      ctx.fill();
      ctx.strokeStyle = "rgba(255, 255, 255, 0.6)";
      ctx.lineWidth = 1;
      ctx.stroke();
      
      ctx.strokeStyle = "rgba(255, 255, 255, 0.4)";
      ctx.lineWidth = 1;
      ctx.setLineDash([2, 2]);
      ctx.beginPath();
      ctx.moveTo(x - 6, baseY);
      ctx.lineTo(x - 6, tipY);
      ctx.stroke();
      ctx.setLineDash([]);
      
      ctx.fillStyle = "rgba(0, 255, 100, 0.95)";
      ctx.font = "9px 'Segoe UI', 'Arial', sans-serif";
      ctx.textAlign = "right";
      ctx.fillText("Base", x - 9, baseY + 3);
      
      ctx.fillStyle = "rgba(255, 150, 50, 0.95)";
      ctx.fillText("Tip", x - 9, tipY + 3);
    }
    
    ctx.restore();
  }

  function draw(profile){
    lastProfile = profile;

    const w = canvas.getBoundingClientRect().width;
    const h = canvas.getBoundingClientRect().height;

    ctx.clearRect(0,0,w,h);
    ctx.fillStyle="#0f0f0f";
    ctx.fillRect(0,0,w,h);

    const center = {x: w * 0.55, y: h * 0.50};

    const wallW = 140;
    const wallH = Math.min(360, h*0.72);
    const wallD = 140;

    const finLen = Math.max(320, w*0.58);
    const bval = (profile.constants && profile.constants.b) ? Number(profile.constants.b) : 0.01;
    const finWidth = Math.max(40, Math.min(100, 48 + 480*bval));
    const finBaseHeight = Math.min(190, wallH*0.45);

    const wallX0 = -wallW, wallX1 = 0;
    const wallY0 = -wallH*0.5, wallY1 = wallH*0.5;
    const wallZ0 = -wallD*0.5, wallZ1 = wallD*0.5;

    const finYBase = wallY0 + wallH*0.15;
    const finZ0 = -finWidth*0.5, finZ1 = finWidth*0.5;

    const Lm = (profile.params && profile.params.L) ? Number(profile.params.L) : 0.12;
    const alpha_m = (profile.params && profile.params.alpha) ? Number(profile.params.alpha) : 0.25;

    const n_shape = 2.0;
    const THICKNESS_GAIN = 0.55;

    function thicknessMetersAt(u){
      const xm = u * Lm;
      const d = Math.max(0, Lm - xm);
      return alpha_m * Math.pow(d, 1.0 / n_shape);
    }

    const px_per_m = finLen / (Lm + 1e-12);
    const th_scale = px_per_m * THICKNESS_GAIN;

    const midY = finYBase + finBaseHeight * 0.35;
    function finTopY(u){
      const th = thicknessMetersAt(u) * th_scale;
      return midY + 0.5 * th;
    }
    function finBotY(u){
      const th = thicknessMetersAt(u) * th_scale;
      return midY - 0.5 * th;
    }

    const Tall = profile.T || [];
    const vmin = profile.T_min, vmax = profile.T_max;

    const maxSlices = 220;
    const nAll = Math.max(2, Tall.length);
    const step = Math.max(1, Math.floor(nAll / maxSlices));
    const T = [];
    for(let i=0;i<nAll;i+=step) T.push(Tall[i]);
    if(T[T.length-1] !== Tall[nAll-1]) T.push(Tall[nAll-1]);
    const n = Math.max(2, T.length);

    const x0 = wallX1;
    const faces = [];

    const W_front = [
      {x:wallX0,y:wallY0,z:wallZ1},
      {x:wallX1,y:wallY0,z:wallZ1},
      {x:wallX1,y:wallY1,z:wallZ1},
      {x:wallX0,y:wallY1,z:wallZ1},
    ];
    const W_right = [
      {x:wallX1,y:wallY0,z:wallZ1},
      {x:wallX1,y:wallY0,z:wallZ0},
      {x:wallX1,y:wallY1,z:wallZ0},
      {x:wallX1,y:wallY1,z:wallZ1},
    ];
    const W_top = [
      {x:wallX0,y:wallY1,z:wallZ1},
      {x:wallX1,y:wallY1,z:wallZ1},
      {x:wallX1,y:wallY1,z:wallZ0},
      {x:wallX0,y:wallY1,z:wallZ0},
    ];
    faces.push({poly:W_top,   fill:"rgba(255,255,255,0.22)", stroke:"rgba(255,255,255,0.22)"});
    faces.push({poly:W_right, fill:"rgba(255,255,255,0.14)", stroke:"rgba(255,255,255,0.18)"});
    faces.push({poly:W_front, fill:"rgba(255,255,255,0.28)", stroke:"rgba(255,255,255,0.26)"});

    const baseTopY = finTopY(0);
    const baseBotY = finBotY(0);
    const F_base = [
      {x:x0,y:baseBotY,z:finZ0},
      {x:x0,y:baseBotY,z:finZ1},
      {x:x0,y:baseTopY,z:finZ1},
      {x:x0,y:baseTopY,z:finZ0},
    ];
    faces.push({poly:F_base, fill:"rgba(255,255,255,0.07)", stroke:"rgba(255,255,255,0.10)"});

    for(let i=0;i<n-1;i++){
      const u0 = i/(n-1);
      const u1 = (i+1)/(n-1);
      const xi0 = x0 + finLen*u0;
      const xi1 = x0 + finLen*u1;

      const y0t = finTopY(u0), y1t = finTopY(u1);
      const y0b = finBotY(u0), y1b = finBotY(u1);

      const tmid = (T[i] + T[i+1]) * 0.5;
      const [rr,gg,bb] = colorFor(tmid, vmin, vmax);
      const fillC = rgb(Math.round(rr*255),Math.round(gg*255),Math.round(bb*255));

      faces.push({poly:[
        {x:xi0,y:y0t,z:finZ0},
        {x:xi1,y:y1t,z:finZ0},
        {x:xi1,y:y1t,z:finZ1},
        {x:xi0,y:y0t,z:finZ1},
      ], fill: fillC, stroke:null, shade:true});

      faces.push({poly:[
        {x:xi0,y:y0b, z:finZ0},
        {x:xi1,y:y1b, z:finZ0},
        {x:xi1,y:y1t, z:finZ0},
        {x:xi0,y:y0t, z:finZ0},
      ], fill: fillC, stroke:null, shade:true});

      faces.push({poly:[
        {x:xi0,y:y0b, z:finZ1},
        {x:xi0,y:y0t, z:finZ1},
        {x:xi1,y:y1t, z:finZ1},
        {x:xi1,y:y1b, z:finZ1},
      ], fill: fillC, stroke:null, shade:true});

      faces.push({poly:[
        {x:xi0,y:y0b,z:finZ0},
        {x:xi1,y:y1b,z:finZ0},
        {x:xi1,y:y1b,z:finZ1},
        {x:xi0,y:y0b,z:finZ1},
      ], fill: fillC, stroke:null, shade:true});
    }

    const projected = faces.map(f=>{
      const p = poly2D(f.poly, center);
      return { ...f, pts2:p.pts2, z:p.z };
    });
    projected.sort((a,b)=> b.z - a.z);

    for(const f of projected){
      if(f.shade){
        fillPoly2D(f.pts2, f.fill, null);
        const p0 = f.pts2[0], p2 = f.pts2[2];
        const g = ctx.createLinearGradient(p0.x,p0.y, p2.x,p2.y);
        g.addColorStop(0, "rgba(255,255,255,0.10)");
        g.addColorStop(1, "rgba(0,0,0,0.18)");
        fillPoly2D(f.pts2, g, null);
      }else{
        fillPoly2D(f.pts2, f.fill, f.stroke);
      }
    }

    ctx.strokeStyle="rgba(255,255,255,0.22)";
    ctx.lineWidth=1.6;

    const edgeN = 24;
    const ridge0_top=[], ridge1_top=[], ridge0_bot=[], ridge1_bot=[];
    for(let i=0;i<=edgeN;i++){
      const u=i/edgeN;
      ridge0_top.push({x:x0+finLen*u, y:finTopY(u), z:finZ0});
      ridge1_top.push({x:x0+finLen*u, y:finTopY(u), z:finZ1});
      ridge0_bot.push({x:x0+finLen*u, y:finBotY(u), z:finZ0});
      ridge1_bot.push({x:x0+finLen*u, y:finBotY(u), z:finZ1});
    }
    strokePath3D(ridge0_top, center);
    strokePath3D(ridge1_top, center);

    ctx.strokeStyle="rgba(255,255,255,0.16)";
    ctx.lineWidth=1.3;
    strokePath3D(ridge0_bot, center);
    strokePath3D(ridge1_bot, center);

    ctx.strokeStyle="rgba(255,255,255,0.14)";
    ctx.lineWidth=1.1;
    strokePath3D([F_base[0],F_base[1],F_base[2],F_base[3],F_base[0]], center);

    const axisFrom = project({x:x0+finLen*0.80, y:midY, z:finZ1}, center);
    ctx.fillStyle="rgba(255,255,255,0.70)";
    ctx.font="11px ui-monospace, Menlo, Consolas, monospace";
    ctx.fillText("+x", axisFrom.x+6, axisFrom.y+3);

    drawTempToolbar(center, vmin, vmax, profile);
  }

  async function poll(){
    try{
      const res = await fetch("/state", {cache:"no-store"});
      const s = await res.json();
      const conv = s.convergence || {};

      if(conv.status === "error"){
        const err = (s.error || "unknown error");
        setStatus(false, "error: " + err);
        applyMsg.textContent = "❌ " + err;
        return;
      }

      setStatus(true, conv.status || "ok");

      if(s.profile && s.version !== lastVersion){
        lastVersion = s.version;
        const p = s.profile;
        const a = s.analysis;

        if(a){
          document.getElementById("info").innerHTML =
            `b = ${p.constants.b.toFixed(6)}<br/>`+
            `C = ${p.constants.C.toFixed(6)}<br/>`+
            `A = ${p.constants.A.toFixed(6)}<br/>`+
            `T_base = ${p.T_base.toFixed(2)} °C<br/>`+
            `T_tip  = ${p.T_tip.toFixed(2)} °C<br/>`+
            `<span class="pill" style="display:${a.used_fallback_points ? "inline-block":"none"};margin-top:3px;font-size:10px;">Spline fallback points</span>`;

          if (a.target_errors) {
            elErrTarget.textContent = `T_target avg abs=${a.target_errors.avg_abs.toExponential(3)}, avg rel=${a.target_errors.avg_rel_percent.toExponential(3)}%`;
          } else {
            elErrTarget.textContent = `T_target avg abs=-, avg rel=-`;
          }
          
          elErrT.textContent = `T_interp avg abs=${a.spline_temp_errors.avg_abs.toExponential(3)}, avg rel=${a.spline_temp_errors.avg_rel_percent.toExponential(3)}%`;
          elErrQ.textContent = `q_numerical avg abs=${a.flux_errors.avg_abs.toExponential(3)}, avg rel=${a.flux_errors.avg_rel_percent.toExponential(3)}%`;
          elErrQi.textContent = `q_interp avg abs=${a.flux_interp_errors.avg_abs.toExponential(3)}, avg rel=${a.flux_interp_errors.avg_rel_percent.toExponential(3)}%`;

          locTable.innerHTML = "";
          (a.locations || []).forEach(row=>{
            const tr=document.createElement("tr");
            let errorText = "-";
            let relErrorText = "-";
            
            if(row.ok && row.err !== null && row.T_target !== 0){
              errorText = row.err.toExponential(2);
              const relError = (row.err / row.T_target) * 100;
              relErrorText = relError.toExponential(2) + "%";
            }
            
            tr.innerHTML =
              `<td>${row.T_target.toFixed(3)}</td>`+
              `<td>${row.x===null?"-":row.x.toFixed(6)}</td>`+
              `<td>${errorText}</td>`+
              `<td>${relErrorText}</td>`;
            locTable.appendChild(tr);
          });


          fluxTable.innerHTML = "";
          (a.sample_flux_table || []).forEach(r=>{
            const tr=document.createElement("tr");
            tr.innerHTML =
              `<td>${r.x.toFixed(6)}</td>`+
              `<td>${r.T.toFixed(3)}</td>`+
              `<td>${r.q_spline.toExponential(2)}</td>`+
              `<td>${r.q_exact.toExponential(2)}</td>`+
              `<td>${r.rel_err_percent.toExponential(2)}</td>`;
            fluxTable.appendChild(tr);
          });


          tempInterpTable.innerHTML = "";
          (a.temp_interp_table || []).forEach(r=>{
            const tr=document.createElement("tr");
            tr.innerHTML =
              `<td>${r.x.toFixed(6)}</td>`+
              `<td>${r.T_interp.toFixed(3)}</td>`+
              `<td>${r.T_exact.toFixed(3)}</td>`+
              `<td>${r.abs_err.toExponential(2)}</td>`+
              `<td>${r.rel_err_percent.toExponential(2)}</td>`;
            tempInterpTable.appendChild(tr);
          });


          fluxInterpTable.innerHTML = "";
          (a.flux_interp_table || []).forEach(r=>{
            const tr=document.createElement("tr");
            tr.innerHTML =
              `<td>${r.x.toFixed(6)}</td>`+
              `<td>${r.q_interp.toExponential(2)}</td>`+
              `<td>${r.q_exact.toExponential(2)}</td>`+
              `<td>${r.abs_err.toExponential(2)}</td>`+
              `<td>${r.rel_err_percent.toExponential(2)}</td>`;
            fluxInterpTable.appendChild(tr);
          });

        }else{
          document.getElementById("info").innerHTML =
            `b = ${p.constants.b.toFixed(6)}<br/>`+
            `C = ${p.constants.C.toFixed(6)}<br/>`+
            `A = ${p.constants.A.toFixed(6)}<br/>`+
            `T_base = ${p.T_base.toFixed(2)} °C<br/>`+
            `T_tip  = ${p.T_tip.toFixed(2)} °C<br/>`+
            `<span class="pill" style="display:inline-block;margin-top:3px;font-size:10px;">Analysis computing…</span>`;
        }

        lastProfile = p;
        requestDraw();
      }
    }catch(e){
      setStatus(false, "cannot fetch /state (server down?)");
    }
  }

  function gather(){
    return {
      K_AL:Number(elk.value),
      T_b:Number(elTb.value),
      T_inf:Number(elTi.value),
      h:Number(elh.value),
      L:Number(elL.value),
      alpha:Number(elA.value),
      term:Number(elterm.value),
      n_targets:Number(elntargets.value),
    };
  }

  document.getElementById("applyBtn").addEventListener("click", async ()=>{
    applyMsg.textContent="Applying...";
    try{
      const res = await fetch("/config", {
        method:"POST",
        headers:{"Content-Type":"application/json"},
        body: JSON.stringify(gather())
      });
      const out = await res.json().catch(()=>({}));
      if(!res.ok || !out.ok){
        applyMsg.textContent="❌ " + (out.error || ("HTTP " + res.status));
        return;
      }
      applyMsg.textContent="✅ Applied. Recomputing...";
    }catch(e){
      applyMsg.textContent="❌ " + e;
    }
  });

  poll();
  setInterval(poll, 300);
</script>
</body>
</html>
"""

@app.route("/")
def index():
    """Serve the main HTML interface"""
    return Response(INDEX_HTML, mimetype="text/html")

if __name__ == "__main__":
    sim_thread = threading.Thread(target=simulation_loop, daemon=True)
    sim_thread.start()

    print("Starting Flask server on http://127.0.0.1:8000")
    app.run(host="127.0.0.1", port=8000, debug=True, use_reloader=False)