"""Generate the two six-tetrahedron references from Jiong Chen's cubic_sym_sh.f90."""
import ctypes
import itertools
import numpy as np

lib = ctypes.CDLL('./chen.dylib')
def call(name, size, *args):
    args = [np.ascontiguousarray(x, dtype=np.float64) for x in args]
    result = np.empty(size)
    func = getattr(lib, name + '_')
    func.restype = None
    func(*(ctypes.c_void_p(x.ctypes.data) for x in [result] + args))
    return result

def coefficients(angles):
    # Recover each coordinate by differencing the squared residual to +/-e_i.
    def residual(target):
        return call('sh_residual', 1, angles, target)[0]
    return np.array([(residual(-e) - residual(e)) / 4 for e in np.eye(9)])

def minimize(terms, start):
    # Independent dense BFGS with Armijo backtracking on the small ZYZ problem.
    def evaluate(x):
        result, grad = 0., np.zeros_like(x)
        for name, ids, params in terms:
            local = x[ids]
            result += call(name, 1, local, *params)[0]
            grad[ids] += call(name+'_jac', local.size, local, *params).reshape(local.shape)
        return result, grad.ravel()
    x = start.copy()
    identity = np.eye(x.size)
    inverse = identity / 1000
    value, grad = evaluate(x)
    for step in range(500):
        if np.linalg.norm(grad) < 1e-7:
            break
        delta = -inverse @ grad
        for _ in range(40):
            new = x + delta.reshape(x.shape)
            f, g = evaluate(new)
            if f <= value + 1e-4 * delta @ grad + 1e-14:
                break
            delta *= .5
        y = g - grad
        if delta @ y < 1e-20:
            break
        transform = identity - np.outer(delta, y) / (delta @ y)
        inverse = transform @ inverse @ transform.T + np.outer(delta, delta) / (delta @ y)
        x, value, grad = new, f, g
    print('energy',value,'gradient',np.linalg.norm(grad),'steps',step)
    assert np.linalg.norm(grad) < 1e-4
    return x

vertices = np.array([[i&1,(i>>1)&1,i>>2] for i in range(8)],float)
vertices[0] += [-.08,.03,.04]
vertices[7] += [.07,.05,-.06]
cells = []
for a,b,c in itertools.permutations(range(3)):
    pair = [1<<a,(1<<a)+(1<<b)]
    cells.append([0,*(pair if b==(a+1)%3 else pair[::-1]),7])
faces, incident, local = {}, {}, []
volumes, centers, gradients = [], [], []
for t, tet in enumerate(cells):
    p = vertices[tet]
    centers.append(p.mean(axis=0))
    sides = p[1:] - p[0]
    volumes.append(abs(np.linalg.det(sides))/6)
    g = -3*np.linalg.inv(sides.T)
    gradients.append(np.vstack((-g.sum(axis=0),g)))
    ids = []
    for j in range(4):
        key = tuple(sorted(tet[:j]+tet[j+1:]))
        idx = faces.setdefault(key,len(faces))
        incident.setdefault(idx,[]).append(t)
        ids.append(idx)
    local.append(ids)

for cell_based in [False,True]:
    terms, boundary, pairs = [], [], []
    for face,i in faces.items():
        adj = incident[i]
        if len(adj)==1:
            p,q,r = vertices[list(face)]
            normal = np.cross(q-p,r-p)
            area = np.linalg.norm(normal)/2
            x,y,z = normal/(2*area)
            angles = [np.arctan2(y,-x),np.arccos(z),0.]
            boundary.append((adj if cell_based else [i],angles,area))
        elif cell_based:
            s,t = adj
            pairs.append((adj,(volumes[s]+volumes[t])/np.linalg.norm(centers[s]-centers[t])**2))
    area_sum = sum(a for _,_,a in boundary)
    for ids,angles,area in boundary:
        terms.append(('cubic_sym_align',ids,[angles,1000*area/area_sum]))
    if cell_based:
        total = sum(w for _,w in pairs)
        for ids,w in pairs:
            terms.append(('cubic_sym_smooth_tet',ids,[w/total]))
    else:
        for ids,g,v in zip(local,gradients,volumes):
            terms.append(('cubic_sym_smooth',ids,[g,v/np.cbrt(sum(volumes))]))
    # A quarter turn around Y represents the identity frame away from the ZYZ pole.
    start = np.tile([0,np.pi/2,0],(len(cells) if cell_based else len(faces),1))
    rotations = minimize(terms,start)
    field = np.array([coefficients(r) for r in rotations])
    if not cell_based:
        def project(ids):
            mean = field[ids].mean(axis=0)
            return coefficients(minimize([('sh_residual',[0],[mean])], start[:1])[0])
        field = np.array([project(ids) for ids in local])
    field[:,1::2] *= -1
    np.savetxt('chen_cell.txt' if cell_based else 'chen_face.txt',field,fmt='%.15g')
