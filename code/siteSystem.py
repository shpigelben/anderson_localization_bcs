import numpy as np
import matplotlib.pyplot as plt
from scipy.linalg import expm
import itertools as itt

class SiteSystem():
    '''
    Creates a discrete and finite Hilbert space (site system) 
    in position basis with a specified number of sites.
    '''
    
    def __init__(self, sites: int):
        self.sites = sites
        self.dim = 2**sites
        # self.base = self.basis()
        self.C, self.C_d = self.C()
        
    def basis(self):
        vectors = np.identity(self.dim, dtype = np.int8)
        states = list(itt.product([0, 1], repeat=self.sites))
        states = self.sortByOnes(states)
        basis = []
        for i in range(self.dim):
            basis.append((states[i], vectors[i]))       
        return basis
    
    def translate(self, arg, printer = 0):
        '''
        depending on the arguement type, translating either stats to basis vectors
        or a vectors into states.
        '''
        
        basis = self.basis()
        if type(arg) == tuple:
            for i in range(self.dim):
                if arg == basis[i][0]:
                    return basis[i][1]
                
        elif type(arg) == np.ndarray:
            indices = np.where(np.round(arg,5)!=0)[0]
            states = []
            string = ''
            for i in indices:
                phase = np.round(arg[i],3)
                states.append([phase,basis[i][0]])
                if np.sign(phase) == 1.0:
                    sign = '+'
                elif np.sign(phase) == -1.0:
                    sign = '-'
                string = string + ' ' + str(sign) + ' ' + str(np.abs(phase))+'*'+str(basis[i][0])
            if printer == 1:
                return string
            else:
                return states
        
        elif type(arg) == int:
            return basis[arg][0]

# Should become another class object (operator) that inherits from SiteSystem                
                
    def C(self):       
        basis = self.basis()
        N = self.sites
        C_list = []
        for site in range(N):
            # creates a matrix for sites 0 -> N-1
            A = np.zeros((self.dim, self.dim))
            for j in range(self.dim): 
                copy = np.copy(basis[j][0])
                if copy[site] == 1:
                    nu = np.sum(basis[j][0][:site])
                    copy[site] = 0
                    for i in range(self.dim):
                        if tuple(copy) == basis[i][0]:
                            A[i,j] = (-1)**nu
            C_list.append(A)
        
        C_d_list = []
        for site in range(N):
            C_d_list.append( np.transpose(C_list[site]) )
        
        return np.array(C_list), np.array(C_d_list)

    def Potential(self, E):
        N = self.sites
        M = self.dim
        P = np.zeros((M,M))
        for x in range(N):
            P = P + ((x+1)*E)*np.dot(self.C_d[x],self.C[x])
        return P

    def Coupling(self, U):
        N = self.sites
        M = self.dim
        Cp = np.zeros((M,M))
        for x in range(N):
            x=x%N ; xx=(x+1)%N
            Cp = Cp + U*np.dot(self.C_d[x],self.C_d[xx]) + np.dot(self.C[xx],self.C[x])
        return Cp
        
    def Translation(self,J):
        N = self.sites
        M = self.dim
        T = np.zeros((M,M))
        for x in range(N):
            x=x%N ; xx = (x+1)%N
            T = T + np.dot(self.C_d[xx],self.C[x]) + np.dot(self.C_d[x],self.C[xx])        
        return -J*T

# diagonalized (for sanity check against Translation)    
    
    def Translation_k(self):
        N = self.sites
        M = self.dim
        basis = self.basis()
        V = []
        for m in range(M):
            state = list(basis[m][0])
            eig = 0
            for n in range(N):
                eig = eig + np.cos((2*np.pi/N)*n)*state[n]
            V.append(2*eig)
    
        T = np.zeros((M,M))
        for i in range(M):
            T[i,i] = V[i]
        return T

    def act(self,operator: list, vec1, printer = 0):
        
        vec2 = np.dot(operator,vec1)
        if printer == 1:
            state1 = self.translate(vec1,1);
            state2 = self.translate(vec2,1);
            print(state1 ,'-->', state2)
        return vec2

    def state(self, i):
        return self.basis()[i][0]

    def evolve(self, H:list, psi_0: list, t:float): 
        U = expm(1j*t*H)
        psi_t = self.act(U, psi_0)
        return psi_t 

    def timeSeries(self, H: list, psi_0: list, tf:float, t0 = 0.01, dt = 0.01):
        Time = np.arange(t0,tf,dt)
        N = len(self.evolve(H,psi_0,1))
        S = np.zeros((N,len(Time)))
        print(N)
        j = 0
        for t in Time:
            R = self.evolve(H, psi_0, t)
            for n in range(N):
                S[n,j] = np.abs(R[n][0])**2
            j = j + 1
        
        fig, ax = plt.subplots(N,1,figsize = (1.2*N,N), sharex=True)
        for n in range(N):
            ax[n].plot(Time,S[n])
            ax[n].set_title(f'{R[n][1]}')
        plt.tight_layout()

    def timeEvolution(self, H: list, psi_0: list, tf:float, t0 = 0.01, dt = 0.01, figSize = (5,20)):
        Time = np.arange(t0,tf,dt)
        S = []

        for t in Time:
            psi_t = self.evolve(H, psi_0, t)
            St = np.zeros(self.sites)
            for x in range(self.sites):
                prob = np.vdot(psi_t, np.dot( np.dot(self.C_d[x],self.C[x]), psi_t))
                St[x] = np.round(np.real(prob),5)
            S.append(St)
        
        fig, ax = plt.subplots(1,1, figsize = figSize)
        plot = ax.imshow(S, aspect='auto',cmap='magma', vmin = 0.0, vmax=1.0)
        fig.colorbar(plot)
        
    def sortByOnes(self, A:list):
        N = len(A)
        c = 0
        while c < (N-1):
            c=0
            for i in range(N-1):
                a = np.sum(list(A[i]))
                aa = np.sum(list(A[i+1]))
                if aa < a:
                    A[i], A[i+1] = A[i+1], A[i]
                else:
                    c += 1
        return A