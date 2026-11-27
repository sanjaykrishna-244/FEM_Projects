import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.linalg import eigh
from scipy.signal import find_peaks

import btpmodel.geometry.crosssection as sec
import btpmodel.geometry.definition as defin
import btpmodel.material as mat
import btpmodel.entities as ent

alum = mat.Material(E = 71e9, rho = 2700, nu = 0.33)
rect = sec.Rectangle(width=40e-3, thickness=1e-3)

beam1 = defin.StraightBeam_element(
    start = (-0.1, 0),
    end = (0.1, 0),
    section = rect,
    material = alum
); N1 = 400

beam2 = defin.StraightBeam_element(
    start = (-0.0625, 0.005),
    end = (0.0625, 0.005),
    section = rect,
    material = alum
); N2 = 250

frame = np.array([(beam1, N1), (beam2, N2)])

X = []
Y = []
N = 0
XY_beams = []
for beam in frame:
    n = beam[1] + 1
    N += n
    beamobject = beam[0]
    beamtype = beamobject.type
    if beamtype == "Straight":
        x = np.round(np.linspace(beamobject.start[0], beamobject.end[0], n), 6)
        y = np.round(np.linspace(beamobject.start[1], beamobject.end[1], n), 6)
    
    xy = np.array([x, y]).T
    XY_beams.append((beam, xy))
    x = x.tolist(); X += x
    y = y.tolist(); Y += y

XY = np.array([X, Y]).T
_, idx = np.unique(XY, axis = 0, return_index = True)
XY = XY[np.sort(idx)]
nodesmap = {tuple(xy) : ent.node(i, tuple(xy)) for i, xy in enumerate(XY)}
nodes = list(nodesmap.values())

elements = []
i = 0
for beam in XY_beams:
    xy = beam[1]
    for j in range(len(xy) - 1):
        elem_i = ent.element1D(i, nodesmap[tuple(xy[j])], nodesmap[tuple(xy[j+1])], beam[0])
        elements.append(elem_i)
        i += 1

plt.figure()
for element in elements:
    x = [element.node1.coords[0], element.node2.coords[0]]
    y = [element.node1.coords[1], element.node2.coords[1]]
    plt.plot(x, y, color = (1, 0, 1))
plt.axis('equal')
plt.grid()
plt.show()

alldofs = len(nodes) * 2
K = np.zeros((alldofs, alldofs))
M = np.zeros((alldofs, alldofs))

for element in elements:
    ke = element.Ke()
    me = element.Me()

    dofs = element.dof()

    K[np.ix_(dofs, dofs)] += ke
    M[np.ix_(dofs, dofs)] += me

# __ Connection 1 __:
k_s = 80000
k_t = 80
conmatrix = np.array([[k_s, 0, -k_s, 0],
                      [0, k_t, 0, -k_t],
                      [-k_s, 0, k_s, 0],
                      [0, -k_t, 0, k_t]])
botnode1 = (-0.055, 0)
topnode1 = (-0.055, 0.005)
dofs1 = [nodesmap[botnode1].ID*2, nodesmap[botnode1].ID*2+1, nodesmap[topnode1].ID*2, nodesmap[topnode1].ID*2+1]
botnode2 = (0.055, 0)
topnode2 = (0.055, 0.005)
dofs2 = [nodesmap[botnode2].ID*2, nodesmap[botnode2].ID*2+1, nodesmap[topnode2].ID*2, nodesmap[topnode2].ID*2+1]

K[np.ix_(dofs1, dofs1)] += conmatrix
K[np.ix_(dofs2, dofs2)] += conmatrix


natfreqs, phi = eigh(K, M)
natfreqs = np.sqrt(natfreqs)/(2*np.pi)
print(natfreqs[2:30])

for i in range(2, 12):
    plt.figure()
    for element in elements:
        id1 = element.node1.ID*2
        id2 = element.node2.ID*2
        v = phi[[id1, id2], i] * 0.0005
        x = [element.node1.coords[0], element.node2.coords[0]]
        y = [element.node1.coords[1], element.node2.coords[1]] + v
        plt.plot(x, y, color = (1, 0, 1))
    plt.axis('equal')
    plt.title(f'Mode = {natfreqs[i]:.2f} Hz')
    plt.grid()
plt.show()


def harmonic_modalsuperposition(loading, frequencies, K, M, retainedmodes, phi, C = None):
    # Modesahpes matrix of column vectors of modes shapes that are direct solution of modal analysis
    # naturalfreq: set of retained natural frequencies whose modeshape are used to calculate the FRF
    N = K.shape[0] 
    alldofs = np.arange(0, N)
    print(alldofs.shape)
    fixeddofs = []
    freedofs = np.setdiff1d(alldofs, fixeddofs)

    F = u = np.zeros(N)
    loadeddofs = loading.ID*2
    F[loadeddofs] = 1
    
    if C is None:
        C = np.zeros_like(K)

    modeshapes = phi[freedofs, :]
    retainedmodes = min(retainedmodes, len(freedofs))

    K_red = K[np.ix_(freedofs, freedofs)]
    M_red = M[np.ix_(freedofs, freedofs)]
    C_red = C[np.ix_(freedofs, freedofs)]
    F_red = F[np.ix_(freedofs)]
    phi = modeshapes[:, :retainedmodes]

    Km = phi.T @ K_red @ phi; Km = np.round(Km, 8)
    Mm = phi.T @ M_red @ phi; Mm = np.round(Mm, 8)
    Cm = phi.T @ C_red @ phi; Cm = np.round(Cm, 8)
    Fm = phi.T @ F_red

    k = np.diag(Km)
    m = np.diag(Mm)
    c = np.diag(Cm)
    responses = []

    for i, f in enumerate(frequencies):
        w = 2 * np.pi * f
        D = k - (w ** 2) * m + 1j * w * c
        q = Fm / D
        u = phi @ q
        responses.append(u)

    responses = np.array(responses).T
    U = np.zeros((N, len(frequencies)), dtype=complex)
    U[freedofs, :] = responses

    return {
        "Deformations" : U,
        "Loading vector" : F
    }


excite = nodesmap[(-0.0625, 0.005)]
sweepfreq = np.arange(1, 10000, 0.1)

a = 0.076969501
b = 3.1818513e-7
C = a*M + b*K
