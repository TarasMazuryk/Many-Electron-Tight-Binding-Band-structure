#PsiA=⟨ΦA(x − χA − na)|H|ΦA(x − χA − na)⟩
#t=⟨ΦA(x − χA − na)|H|ΦA(x − χA − (n+1)a)⟩ or ⟨ΦA(x − χA − na)|Hˆ |ΦA(x − χA − (n-1)a)⟩
#Coupling=⟨ΦA(x − χA − na)|H|ΦB(x − χA − na)⟩
import numpy as np
import matplotlib.pyplot as plt
import scipy.linalg as linalg
import math
#General script in order to obtain band structure for all the cases
# Coupling values extracted for S0-->S1
t_values_S1 = [-4.8,25.7]
#Direct bands T1T1
T1T1=[-1.2,0]

gamma1_sf=[]
gamma2_sf=[]

#CT-enhanced effect
t_values_S1_enhanced=[22.7,27.1]
T1T1_enhanced=[]
#sf fission bands CT-enhanced
c1=[4.3,0.5]
c2=[0,0]


#Different interactions
interactions=["pair1","pair2"]
#Vectors
vectors=[
    (1,0,0),(1/2,-1/2,0)]
#Define which system we have
def get_lattice_system():
    input_ok = False    # local variable
    while not input_ok:
        print('Lattice systems:')
        print('\t1. Triclinic')
        print('\t2. Monoclinic')
        print('\t3. Orthorhombic-P')
        print('\t4. Tetragonal-P')
        print('\t5. Hexagonal-P')
        print('\t6. Cubic-P')
        print('\t7. Cubic-I')
        print('\t8. Cubic-F')
        print(12 * '-')
        user_selection = input('Please make a selection (1-8): ')
        if user_selection in ('1', '2', '3', '4','5','6','7','8'):
            input_ok = True
        else:
            print('\nInvalid input, must be 1, 2, 3, 4, 5, 6, 7, 8')
    print(12 * '-')
    return user_selection



#Dictionary
def dictionary(interactions,t_values,vectors):
    return {interactions[i]:(t_values[i],vectors[i]) for i in range(len(t_values))}


def band_structure(kx, ky, kz, E0, different_values, concrete_interaction=None):
    E_k_total = E0
    for interaction, (t, (ux, uy, uz)) in different_values.items():
        # General expression of the E(k)
        #E_k = E0 + 2 * t * np.cos(kx * u + ky * v + kz * w)
        phase = 2*np.pi * (kx * ux + ky * uy + kz * uz)
        E_k = 2 * t * np.cos((phase))
        if concrete_interaction is None:
            E_k_total += E_k
        elif interaction == concrete_interaction:
            return E0+E_k
    return E_k_total

def get_user_choice_input(interactions):
    while True:
    #Get user choice what kind of energy he wants to obtain
        user_input = input("If you want the total energy press 'all', if you want a specific interaction, enter its name (e.g., 'AB'): ")
        if user_input.lower() == "all":
            return None
        elif user_input in interactions:
            return user_input
        else:
            print("This interaction does not exist. Please try again.")

def diagonalize_matrix(a):
    return linalg.eigh(a)

def system_dimension(vectors):
    vectors=np.array(vectors)
    #Identify which value is different to zero
    vectors=np.any(vectors!=0, axis=0)
    #Identify the dimensionality of the system
    dim=np.count_nonzero(vectors)
    return dim

def system_direction(vectors, choice,dim):
    vectors = np.array(vectors)
    direction_axis = np.any(vectors != 0, axis=0)
    if dim == 1:  # 1D
        if direction_axis[0]:  # X-AXIS
            k_values=np.array([[k,0,0] for k in np.linspace(0, 1/2, 60)])
        elif direction_axis[1]:  # Y-AXIS
            k_values=np.array([[0,k,0] for k in np.linspace(0, 1/2, 60)])
        elif direction_axis[2]:  # Z-AXIS
            k_values=np.array([[0,0,k] for k in np.linspace(0, 1/2, 60)])
        return k_values[:,0], k_values[:,1], k_values[:,2]

    if choice=='1': #Triclinic
        G=np.array([0,  0,  0])
        Z=np.array([0,    0,  1/2])
        Y=np.array([0,    1/2,    0])
        X=np.array([1/2,  0,    0])
        V=np.array([1/2,    1/2,  0])
        U=np.array([1/2,  0,  1/2])
        T=np.array([0,  1/2,    1/2])
        R=np.array([1/2,    1/2,    1/2])
        if dim == 2:  # Triclinic
            plane = list(np.where(direction_axis)[0])  # Detect the plane. I obtain in which index I have True
            if plane==[0,1]:  # XY Plane
                segments=[
                np.linspace(G,X,100,endpoint=False),
                np.linspace(X,V,100,endpoint=False),
                np.linspace(V,Y,100,endpoint=False),
                np.linspace(Y,G,100,endpoint=False),]
                k_path=np.vstack(segments)
                return k_path
            elif plane == [0,2]:  # XZ Plane
                segments=[
                np.linspace(G,X,100,endpoint=False),
                np.linspace(X,U,100,endpoint=False),
                np.linspace(U,Z,100,endpoint=False),
                np.linspace(Z,G,100,endpoint=False),]
                k_path=np.vstack(segments)
                return k_path

            elif plane == [1,2]:  # YZ Plane
                segments=[
                np.linspace(G,Y,100,endpoint=False),
                np.linspace(Y,T,100,endpoint=False),
                np.linspace(T,Z,100,endpoint=False),
                np.linspace(Z,G,100,endpoint=False),]
                k_path=np.vstack(segments)
                return k_path
        else:# 3D-Triclinic
            segments=[
                np.linspace(G,X,100,endpoint=False),
                np.linspace(X,V,100,endpoint=False),
                np.linspace(V,Y,100,endpoint=False),
                np.linspace(Y,T,100,endpoint=False),
                np.linspace(T,R,100,endpoint=False),
                np.linspace(R,U,100,endpoint=False),
                np.linspace(U,Z,100,endpoint=False),
                np.linspace(Z,G,100,endpoint=False),]
            k_path=np.vstack(segments)

            return k_path

   
    elif choice=='2': #Monoclinic-P
        G=np.array([0,  0,  0])
        B=np.array([0,    0,  1/2])
        D=np.array([0,    1/2,    1/2])
        Z=np.array([0,  1/2,    0])
        C=np.array([1/2,    1/2,  0])
        E0=np.array([1/2,  1/2,  1/2])
        Y=np.array([1/2,  0,    0])
        A0=np.array([1/2,    0,    1/2])
        if dim == 2:  # 2D Monoclinic-P
            plane = list(np.where(direction_axis)[0])  # Detect the plane. I obtain in which index I have True

            if plane==[0,1]:  # XY Plane
                segments=[
                np.linspace(G,Y,100,endpoint=False),
                np.linspace(Y,C,100,endpoint=False),
                np.linspace(C,Z,100,endpoint=False),
                np.linspace(Z,G,100,endpoint=False),]
                k_path=np.vstack(segments)
                return k_path
            elif plane == [0,2]:  # XZ Plane
                segments=[
                np.linspace(G,B,100,endpoint=False),
                np.linspace(B,A0,100,endpoint=False),
                np.linspace(A0,Y,100,endpoint=False),
                np.linspace(Y,G,100,endpoint=False),]
                k_path=np.vstack(segments)
                return k_path

            elif plane == [1,2]:  # YZ Plane
                segments=[
                np.linspace(G,B,100,endpoint=False),
                np.linspace(B,D,100,endpoint=False),
                np.linspace(D,Z,100,endpoint=False),
                np.linspace(Z,G,100,endpoint=False),]
                k_path=np.vstack(segments)
                return k_path
        else:# 3D-Monoclinic-P
            segments=[
                np.linspace(G,B,100,endpoint=False),
                np.linspace(B,D,100,endpoint=False),
                np.linspace(D,Z,100,endpoint=False),
                np.linspace(Z,C,100,endpoint=False),
                np.linspace(C,E0,100,endpoint=False),
                np.linspace(E0,Y,100,endpoint=False),
                np.linspace(Y,A0,100,endpoint=False),
                np.linspace(A0,G,100,endpoint=False),]
            k_path=np.vstack(segments)

            return k_path
   
    elif choice=='3': #Orthorombic-P
        G=np.array([0,  0,  0])
        X=np.array([1/2,    0,  0])
        S=np.array([1/2,    1/2,    0])
        Y=np.array([0,  1/2,    0])
        U=np.array([1/2,    0,  1/2])
        Z=np.array([0,  0,  1/2])
        T=np.array([0,  1/2,    1/2])
        R=np.array([1/2,    1/2,    1/2])
        if dim == 2:  # 2D Orthorombic-P
            plane = list(np.where(direction_axis)[0])  # Detect the plane. I obtain in which index I have True

            if plane==[0,1]:  # XY Plane
                segments=[
                np.linspace(S,Y,100,endpoint=False),
                np.linspace(Y,G,100,endpoint=False),
                np.linspace(G,X,100,endpoint=False),
                np.linspace(X,S,100,endpoint=False),]
                k_path=np.vstack(segments)
                return k_path
            elif plane == [0,2]:  # XZ Plane
                segments=[
                np.linspace(U,X,100,endpoint=False),
                np.linspace(X,G,100,endpoint=False),
                np.linspace(G,Z,100,endpoint=False),
                np.linspace(Z,U,100,endpoint=False),]
                k_path=np.vstack(segments)
                return k_path

            elif plane == [1,2]:  # YZ Plane
                segments=[
                np.linspace(T,Y,100,endpoint=False),
                np.linspace(Y,G,100,endpoint=False),
                np.linspace(G,Z,100,endpoint=False),
                np.linspace(Z,T,100,endpoint=False),]
                k_path=np.vstack(segments)
                return k_path
        else:# 3D-Orthorombic-P
            segments=[
                np.linspace(G,X,100,endpoint=False),
                np.linspace(X,S,100,endpoint=False),
                np.linspace(S,Y,100,endpoint=False),
                np.linspace(Y,G,100,endpoint=False),
                np.linspace(G,Z,100,endpoint=False),
                np.linspace(Z,U,100,endpoint=False),
                np.linspace(U,R,100,endpoint=False),
                np.linspace(R,T,100,endpoint=False),
                np.linspace(T,Z,100,endpoint=False),]
            k_path=np.vstack(segments)

            return k_path

   
    elif choice=='4': #Tetragonal-P
        G=np.array([0,  0,  0])
        X=np.array([1/2,    0,  0])
        M=np.array([1/2,    1/2,    0])
        Z=np.array([0,  0,  1/2])
        R=np.array([1/2, 0,  1/2])
        A=np.array([1/2,    1/2,    1/2])
        if dim == 2:  # 2D Tetragonal-P
            plane = list(np.where(direction_axis)[0])  # Detect the plane. I obtain in which index I have True

            if plane==[0,1]:  # XY Plane
                segments=[
                np.linspace(G,X,100,endpoint=False),
                np.linspace(X,M,100,endpoint=False),
                np.linspace(M,G,100,endpoint=False),]
                k_path=np.vstack(segments)
                return k_path
            elif plane == [0,2]:  # XZ Plane
                segments=[
                np.linspace(G,X,100,endpoint=False),
                np.linspace(X,R,100,endpoint=False),
                np.linspace(R,Z,100,endpoint=False),
                np.linspace(Z,G,100,endpoint=False),]
                k_path=np.vstack(segments)
                return k_path

            elif plane == [1,2]:  # YZ Plane
                segments=[
                np.linspace(G,Z,100,endpoint=False),
                np.linspace(Z,G,100,endpoint=False),]
                k_path=np.vstack(segments)
                return k_path
        else:# 3D-Tetragonal-P
            segments=[
                np.linspace(G,X,100,endpoint=False),
                np.linspace(X,M,100,endpoint=False),
                np.linspace(M,A,100,endpoint=False),
                np.linspace(A,R,100,endpoint=False),
                np.linspace(R,Z,100,endpoint=False),
                np.linspace(Z,G,100,endpoint=False),]
            k_path=np.vstack(segments)
            return k_path
       
   
    elif choice=='5': #Hexagonal-P
        G=np.array([0,   0,  0])
        K=np.array([2/3, 1/3,  0])
        M=np.array([1/2, 0,  0])
        L=np.array([1/2, 0,  1/2])
        A=np.array([0,   0,  1/2])
        H=np.array([2/3, 1/3, 1/2])
        if dim == 2:  # 2D Hexagonal-P
            plane = list(np.where(direction_axis)[0])  # Detect the plane. I obtain in which index I have True
           
            if plane==[0,1]:  # XY Plane
                segments=[
                np.linspace(G,K,100,endpoint=False),
                np.linspace(K,M,100,endpoint=False),
                np.linspace(M,G,100,endpoint=False),]
                k_path=np.vstack(segments)
                return k_path
            elif plane == [0,2]:  # XZ Plane
                segments=[
                np.linspace(G,A,100,endpoint=False),
                np.linspace(A,L,100,endpoint=False),
                np.linspace(L,M,100,endpoint=False),
                np.linspace(M,G,100,endpoint=False)]
                k_path=np.vstack(segments)
                return k_path
            elif plane == [1,2]:  # YZ Plane
                segments=[
                np.linspace(G,A,100,endpoint=False),
                np.linspace(A,G,100,endpoint=False)]
                k_path=np.vstack(segments)
                return k_path
           
        else:# 3D-Hexagonal-P
            segments=[
                np.linspace(G,K,100,endpoint=False),
                np.linspace(K,M,100,endpoint=False),
                np.linspace(M,L,100,endpoint=False),
                np.linspace(L,H,100,endpoint=False),
                np.linspace(H,A,100,endpoint=False),
                np.linspace(A,G,100,endpoint=False)]
            k_path=np.vstack(segments)
            return k_path
       

    elif choice=='6': #Cubic-P
        G=np.array([0,  0,  0])
        X=np.array([0,  1/2,    0])
        M=np.array([1/2,    1/2,    0])
        R=np.array([1/2,    1/2,    1/2])
        if dim == 2:  # 2D Cubic-P
            plane = list(np.where(direction_axis)[0])  # Detect the plane. I obtain in which index I have True
            if plane==[0,1]:  # XY Plane
                segments=[
                np.linspace(G,X,100,endpoint=False),
                np.linspace(X,M,100,endpoint=False),
                np.linspace(M,G,100,endpoint=False),]
                k_path=np.vstack(segments)
                return k_path
           
        else:   # 3D-Cubic-P
            segments=[
                np.linspace(G,X,100,endpoint=False),
                np.linspace(X,M,100,endpoint=False),
                np.linspace(M,R,100,endpoint=False),
                np.linspace(R,G,100,endpoint=False),]
            k_path=np.vstack(segments)
            return k_path
       
    elif choice=='7': #Cubic-I
        G = np.array([0,     0,    0])
        H = np.array([-1/2,  1/2,  1/2])
        N = np.array([0,     1/2,  0])
        P = np.array([1/4,   1/4,  1/4])
       
        if dim == 2:  # 2D Cubic-I
            raise NotImplementedError("It is not possible to calculate for the 2D, please do it for 1D,3D for the Cubic-I")
       
        else:# 3D-Cubic-I
            segments=[
                np.linspace(G,N,100,endpoint=False),
                np.linspace(N,H,100,endpoint=False),
                np.linspace(H,P,100,endpoint=False),
                np.linspace(P,G,100,endpoint=False),]
            k_path=np.vstack(segments)
            return k_path

    elif choice=='8': #Cubic-F
        G = np.array([0,     0,    0])
        X = np.array([0,     1/2,  1/2])
        L = np.array([1/2,   1/2,  1/2])
        W = np.array([1/4,   3/4,  1/2])
        U = np.array([1/4,   5/8,  5/8])
        K = np.array([3/8,   3/4,  3/8])
        if dim == 2:  # 2D Cubic-F
          raise NotImplementedError("It is not possible to calculate for the 2D, please do it for 1D,3D for the Cubic-F")
        else:# 3D-Cubic-F
            segments=[
                np.linspace(G,X,100,endpoint=False),
                np.linspace(X,W,100,endpoint=False),
                np.linspace(W,K,100,endpoint=False),
                np.linspace(K,G,100,endpoint=False),
                np.linspace(G,L,100,endpoint=False),
                np.linspace(L,U,100,endpoint=False),
                np.linspace(U,W,100,endpoint=False),
                np.linspace(W,L,100,endpoint=False),
                np.linspace(L,K,100,endpoint=False)]
            k_path=np.vstack(segments)
            return k_path


def contour_2D(vectors,choice):
    #First Brillouin Zone
    vectors = np.array(vectors)
    active_axis = np.any(vectors != 0, axis=0)
    plane = list(np.where(active_axis)[0])
    if choice in('1','2','3','4','6'): #The rest of the groups
        if plane == [0, 1]:  # XY Plane
            kx = np.linspace(-1/2,1/2, 200)
            ky = np.linspace(-1/2,1/2, 200)
            KX, KY = np.meshgrid(kx, ky)
            axes = (KX, KY)
            labels = ('kx', 'ky')


        elif plane == [0, 2]:  # XZ Plane
            kx = np.linspace(-1/2,1/2, 200)
            kz = np.linspace(-1/2,1/2, 200)
            KX, KZ = np.meshgrid(kx, kz)
            axes = (KX, KZ)
            labels = ('kx', 'kz')
        elif plane == [1, 2]:  # YZ Plane
            ky = np.linspace(-1/2,1/2, 200)
            kz = np.linspace(-1/2,1/2, 200)
            KY, KZ = np.meshgrid(ky, kz)
            axes = (KY, KZ)
            labels = ('ky', 'kz')

       
    elif choice=='5': #Hexagonal Lattice
        if plane == [0, 1]:  # XY Plane
            kx = np.linspace(-2/3,2/3, 200)
            ky = np.linspace(-1/3,1/3, 200)
            KX, KY = np.meshgrid(kx, ky)
            axes = (KX, KY)
            labels = ('kx', 'ky')

        elif plane == [0, 2]:  # XZ Plane
            kx = np.linspace(-2/3,2/3, 200)
            kz = np.linspace(-1/2,1/2, 200)
            KX, KZ = np.meshgrid(kx, kz)
            axes = (KX, KZ)
            labels = ('kx', 'kz')
        elif plane == [1, 2]:  # YZ Plane
            ky = np.linspace(-1/3,1/3, 200)
            kz = np.linspace(-1/2,1/2, 200)
            KY, KZ = np.meshgrid(ky, kz)
            axes = (KY, KZ)
            labels = ('ky', 'kz')
   
    return axes, labels

# Paleta unificada
COL = {
    "S1": "#000000",         
    "T1T1": "#e07000",        
    "guide": "#aaaaaa"        
}

def get_adiabatic_plot(ax, kx, ky, kz, E0_S1, values_S1, E0_T1T1, values_T1T1, V_const, interactions, concrete_interaction):
    if concrete_interaction is None:
        V_tot = sum(V_const)
        E_k_S1   = band_structure(kx, ky, kz, E0_S1, values_S1, None)
        E_k_T1T1 = band_structure(kx, ky, kz, E0_T1T1, values_T1T1, None)
    else:
        a = interactions.index(concrete_interaction)
        V_tot = V_const[a]
        E_k_S1   = band_structure(kx, ky, kz, E0_S1, values_S1, concrete_interaction)
        E_k_T1T1 = band_structure(kx, ky, kz, E0_T1T1, values_T1T1, concrete_interaction)

    N_k = len(kx)
    E_adiab_high = np.zeros(N_k)
    E_adiab_low  = np.zeros(N_k)
    for i in range(N_k):
        M = np.array([[E_k_S1[i], V_tot],
                      [V_tot, E_k_T1T1[i]]])
        E, _ = diagonalize_matrix(M)
        E_adiab_low[i]  = E[0]
        E_adiab_high[i] = E[1]

    ax.plot(2*kx, E_adiab_low,  color=COL["S1"],   linestyle='-',  linewidth=2.4)  
    ax.plot(2*kx, E_adiab_high, color=COL["T1T1"], linestyle='--', linewidth=2.0)
    ax.set_ylabel(r"$E(k)$")


def get_plots(axs, kx, ky, kz, E0_S1, E0_T1T1, E0_S1_enhanced, E0_T1T1_enhanced,
              values_S1, values_T1T1, values_S1_enhanced, values_T1T1_enhanced,
              A_const, V_const, interactions, concrete_interaction, k_distance, k_labels):  
   
    E_k_S1             = band_structure(kx, ky, kz, E0_S1, values_S1, concrete_interaction)
    E_k_T1T1           = band_structure(kx, ky, kz, E0_T1T1, values_T1T1, concrete_interaction)
    E_k_S1_enhanced    = band_structure(kx, ky, kz, E0_S1_enhanced, values_S1_enhanced, concrete_interaction)
    E_k_T1T1_enhanced  = band_structure(kx, ky, kz, E0_T1T1_enhanced, values_T1T1_enhanced, concrete_interaction)

    # --- First plot ---
    axs[0,0].plot(E_k_S1_enhanced,   color=COL["S1"],   label=r"$E(k)_{\text{S1 enh}}$", linewidth=2.0)
    axs[0,0].plot(E_k_T1T1_enhanced, color=COL["T1T1"], linestyle="--", label=r"$E(k)_{\mathrm{T1T1}}^{\mathrm{enh}}$", linewidth=2.0)
    axs[0,0].plot(E_k_S1,            color=COL["S1"],   label=r"$E(k)_{\text{S1}}$", linewidth=2.4)  
    axs[0,0].plot(E_k_T1T1,          color=COL["T1T1"], linestyle="--", label=r"$E(k)_{\text{T1T1}}$", linewidth=2.0)
    for p in k_distance:
        axs[0,0].axvline(x=p, color=COL["guide"], linestyle="-", linewidth=0.8)
    axs[0,0].set_xticks(k_distance, k_labels)
    axs[0,0].axhline(0, linestyle="--", color=COL["guide"], linewidth=0.6)
    axs[0,0].set_ylabel("E(k)")
    axs[0,0].set_xlim(0, k_distance[-1])
    axs[0,0].legend()
    axs[0,0].set_title("All bands")

    # --- Second plot ---
    axs[0,1].plot(E_k_S1,   color=COL["S1"],   label=r"$E(k)_{\text{S1}}$", linewidth=2.4)
    axs[0,1].plot(E_k_T1T1, color=COL["T1T1"], linestyle='--', label=r"$E(k)_{\text{T1T1}}$", linewidth=2.0)
    for p in k_distance:
        axs[0,1].axvline(x=p, color=COL["guide"], linestyle="-", linewidth=0.8)
    axs[0,1].set_xticks(k_distance, k_labels)
    axs[0,1].axhline(0, linestyle="--", color=COL["guide"], linewidth=0.6)
    axs[0,1].set_xlim(0, k_distance[-1])
    axs[0,1].legend()
    axs[0,1].set_title(r"$E(k)_{\text{S1}}$ vs $E(k)_{\text{T1T1}}$")

    # --- Third plot ---
    axs[0,2].plot(E_k_S1_enhanced,   color=COL["S1"],   label=r"$E(k)_{\text{S1 enh}}$", linewidth=2.0)
    axs[0,2].plot(E_k_T1T1_enhanced, color=COL["T1T1"], linestyle='--', label=r"$E(k)_{\mathrm{T1T1}}^{\mathrm{enh}}$", linewidth=2.0)
    for p in k_distance:
        axs[0,2].axvline(x=p, color=COL["guide"], linestyle="-", linewidth=0.8)
    axs[0,2].set_xticks(k_distance, k_labels)
    axs[0,2].axhline(0, linestyle="--", color=COL["guide"], linewidth=0.6)
    axs[0,2].set_xlim(0, k_distance[-1])
    axs[0,2].legend()
    axs[0,2].set_title(r"$E(k)_{\text{S1 enh}}$ vs $E(k)_{\mathrm{T1T1}}^{\mathrm{enh}}$")

    # --- Fourth plot ---
    get_adiabatic_plot(axs[1,0], kx, ky, kz, E0_S1, values_S1, E0_T1T1, values_T1T1, A_const, interactions, concrete_interaction)
    for p in k_distance:
        axs[1,0].axvline(x=p, color=COL["guide"], linestyle="-", linewidth=0.8)
    axs[1,0].set_xticks(k_distance, k_labels)
    axs[1,0].axhline(0, linestyle="--", color=COL["guide"], linewidth=0.6)
    axs[1,0].set_xlim(0, k_distance[-1])
    axs[1,0].set_title("Adiabatic bands direct")

    # --- Fifth plot ---
    get_adiabatic_plot(axs[1,1], kx, ky, kz, E0_S1_enhanced, values_S1_enhanced, E0_T1T1_enhanced, values_T1T1_enhanced, V_const, interactions, concrete_interaction)
    for p in k_distance:
        axs[1,1].axvline(x=p, color=COL["guide"], linestyle="-", linewidth=0.8)
    axs[1,1].set_xticks(k_distance, k_labels)
    axs[1,1].axhline(0, linestyle="--", color=COL["guide"], linewidth=0.6)
    axs[1,1].set_xlim(0, k_distance[-1])
    axs[1,1].set_title("Adiabatic bands enhanced")



#For adiabatic bands direct T1T1
A_const=[math.sqrt((tA**2 + tB**2)/2) for tA, tB in zip(gamma1_sf,gamma2_sf) ]

#For adiabtic bands T1T1 enhanced
V_const = [ math.sqrt((tA**2 + tB**2)/2) for tA, tB in zip(c1, c2) ]

choice=get_lattice_system()
values_S1=dictionary(interactions,t_values_S1,vectors)
values_T1T1=dictionary(interactions,T1T1,vectors)
values_S1_enhanced=dictionary(interactions,t_values_S1_enhanced, vectors)
values_T1T1_enhanced=dictionary(interactions,T1T1_enhanced,vectors)

dim=system_dimension(vectors)
concrete_interaction=get_user_choice_input(interactions)
E0_S1=10.76
E0_T1T1=8.76
E0_S1_enhanced=10.75
E0_T1T1_enhanced=8.76



#Plots
if dim==1:
    # We obtain the values of the k-points
    kx, ky, kz = system_direction(vectors,
                              choice,
                              dim)  

    E_k_S1 = band_structure(kx, ky, kz,E0_S1, values_S1, concrete_interaction)
    E_k_T1T1= band_structure(kx, ky, kz,E0_T1T1, values_T1T1, concrete_interaction)
    E_k_S1_enhanced = band_structure(kx,ky,kz,E0_S1_enhanced,values_S1_enhanced,concrete_interaction)
    E_k_T1T1_enhanced= band_structure(kx,ky,kz,E0_T1T1_enhanced,values_T1T1_enhanced, concrete_interaction)

    fig, axs = plt.subplots(2, 3, figsize=(14, 8))
    axs[0,0].plot(2*kx,E_k_S1,linestyle='-',color="black",label=r"$E(k)_{\text{S1}}$") #Singlet exciton
    axs[0,0].plot(2*kx,E_k_T1T1, linestyle="--", color="grey", label=r"$E(k)_{\text{T1T1}}$")
    axs[0,0].plot(2*kx,E_k_S1_enhanced,linestyle='-',color="blue",label=r"$E(k)_{\text{S1}}$")
    axs[0,0].plot(2*kx,E_k_T1T1_enhanced, linestyle="--", color="red", label=r"$E(k)_{\text{T1T1}}$")
    axs[0,0].set_title("all")
    axs[0,0].legend()
    #Second plot
    axs[0,1].plot(2*kx,E_k_S1,linestyle='-',color="black",label=r"$E(k)_{\text{S1}}$") #Singlet exciton
    axs[0,1].plot(2*kx,E_k_T1T1, linestyle="--", color="grey", label=r"$E(k)_{\text{T1T1}}$")
    axs[0,1].set_title("Direct")
    axs[0,1].legend()
    #Third plot
    axs[1,0].plot(2*kx,E_k_T1T1_enhanced, linestyle='--', color='grey', label= r"$E(k)_{\mathrm{T1T1}}^{\mathrm{enh}}$")
    axs[1,0].plot(2*kx,E_k_S1_enhanced,linestyle='-',color="black",label=r"$E(k)_{\text{S1}}$")
    axs[1,0].set_title("CT-enhanced")
    axs[1,0].legend()
   
    get_adiabatic_plot(axs[1,1],kx,ky,kz,E0_S1, values_S1, E0_T1T1, values_T1T1, A_const, interactions,concrete_interaction)
    get_adiabatic_plot(axs[1,2],kx,ky,kz,E0_S1_enhanced, values_S1_enhanced, E0_T1T1_enhanced, values_T1T1_enhanced, V_const, interactions,concrete_interaction)

    axs[0,0].set_xlabel(r"$k$")  
    axs[0,0].set_ylabel(r"$E(k)$")
    axs[0,1].set_xlabel(r"$k$")  
    axs[0,1].set_ylabel(r"$E(k)$")
    axs[1,0].set_xlabel(r"$k$")  
    axs[1,0].set_ylabel(r"$E(k)$")
    axs[1,1].set_title("Adiabatic Direct")
    axs[1,2].set_title("Adiabatic CT-enh")
    fig.delaxes(axs[0, 2])
    fig.tight_layout()
    plt.show()

elif dim==2:
    if choice=='1': #Triclinic plot
        # To obtain k-points for 2D
        k_path = system_direction(vectors, choice, dim)
        kx, ky, kz = k_path[:, 0], k_path[:, 1], k_path[:, 2]
        # Detect which axes
        active_axes = list(np.where(np.any(np.array(vectors) != 0, axis=0))[0])
        if active_axes == [0, 1]:  # XY Plane
            k_distance = np.linspace(0, len(kx)-1, 5, dtype=int)
            k_labels = [r"$\Gamma$", "X", "V","Y",r"$\Gamma$"]
        elif active_axes == [0, 2]:  # XZ Plane
            k_distance = np.linspace(0, len(kx)-1, 5, dtype=int)
            k_labels = [r"$\Gamma$", "X", "U","Z", r"$\Gamma$"]
        elif active_axes == [1, 2]:  # YZ Plane
            k_distance = np.linspace(0, len(kx)-1, 5, dtype=int)
            k_labels = [r"$\Gamma$", "Y","T","Z",r"$\Gamma$"]

        fig, axs = plt.subplots(2, 3, figsize=(20, 12))
        get_plots(axs,kx,ky,kz,E0_S1,E0_T1T1,E0_S1_enhanced,E0_T1T1_enhanced,values_S1,values_T1T1,values_S1_enhanced,values_T1T1_enhanced,A_const,V_const,interactions,concrete_interaction,k_distance,k_labels)


        #Plot contour 2D
        axes, labels = contour_2D(vectors,choice)
        if labels == ('kx', 'ky'):
            KX, KY = axes
            KZ = np.zeros_like(KX)
        elif labels == ('kx', 'kz'):
            KX, KZ = axes
            KY = np.zeros_like(KX)
        elif labels == ('ky', 'kz'):
            KY, KZ = axes
            KX = np.zeros_like(KY)

        # Energy
        E_k_2D = band_structure(KX, KY, KZ, E0_S1,  values_S1, concrete_interaction)
        #Plot Contour
        contour = axs[1, 2].contourf(axes[0], axes[1], E_k_2D, levels=50, cmap="viridis")
        contour_lines = axs[1, 2].contour(axes[0], axes[1], E_k_2D, levels=30, colors="red", linewidths=0.8)
        plt.clabel(contour_lines, inline=True, fontsize=5)

        axs[1,2].set_xlabel(r"$%s$" % labels[0])
        axs[1,2].set_ylabel(r"$%s$" % labels[1])
        axs[1,2].axhline(y=0, color="grey", linestyle="-")
        axs[1,2].axvline(x=0, color="grey", linestyle="-")

        if labels == ("kx", "ky"):
            axs[1,2].text(0, 0, r"$\Gamma$", fontsize=10, color="black", ha="center", va="center")
            axs[1,2].text(0, 1/2, r"$Y$", color="black", ha="center", va="center")
            axs[1,2].text(1/2, 0, r"$X$", color="black", ha="center", va="center")
            axs[1,2].text(1/2, 1/2, r"$V$", color="black", ha="center", va="center")
   
        elif labels==("kx","kz"):
            axs[1,2].text(0, 0, r"$\Gamma$", fontsize=10, color="black", ha="center", va="center")
            axs[1,2].text(1/2, 0, r"$X$", color="black", ha="center", va="center")
            axs[1,2].text(0, 1/2, r"$Z$", color="black", ha="center", va="center")
            axs[1,2].text(1/2, 1/2, r"$U$", color="black", ha="center", va="center")
   
        elif labels==("ky","kz"):
            axs[1,2].text(0, 0, r"$\Gamma$", fontsize=10, color="black", ha="center", va="center")
            axs[1,2].text(1/2, 0, r"$Y$", color="black", ha="center", va="center")
            axs[1,2].text(0, 1/2, r"$Z$", color="black", ha="center", va="center")
            axs[1,2].text(1/2, 1/2, r"$T$", color="black", ha="center", va="center")

        fig.colorbar(contour, ax=axs[1,2])
        plt.tight_layout()
        plt.show()
   
    elif choice=='2': #Monoclinic-P
        # To obtain k-points for 2D
        k_path = system_direction(vectors, choice, dim)
        kx, ky, kz = k_path[:, 0], k_path[:, 1], k_path[:, 2]
        # Detect which axes
        active_axes = list(np.where(np.any(np.array(vectors) != 0, axis=0))[0])
        if active_axes == [0, 1]:  # XY Plane
            k_distance = np.linspace(0, len(kx)-1, 5, dtype=int)
            k_labels = [r"$\Gamma$", "Y", "C","Z",r"$\Gamma$"]
        elif active_axes == [0, 2]:  # XZ Plane
            k_distance = np.linspace(0, len(kx)-1, 5, dtype=int)
            k_labels = [r"$\Gamma$", "B", "A0","Y", r"$\Gamma$"]
        elif active_axes == [1, 2]:  # YZ Plane
            k_distance = np.linspace(0, len(kx)-1, 5, dtype=int)
            k_labels = [r"$\Gamma$", "B","D","Z",r"$\Gamma$"]

        fig, axs = plt.subplots(2, 3, figsize=(20, 12))
        get_plots(axs,kx,ky,kz,E0_S1,E0_T1T1,E0_S1_enhanced,E0_T1T1_enhanced,values_S1,values_T1T1,values_S1_enhanced,values_T1T1_enhanced,A_const,V_const,interactions,concrete_interaction,k_distance,k_labels)


        #Plot contour 2D
        axes, labels = contour_2D(vectors,choice)
        if labels == ('kx', 'ky'):
            KX, KY = axes
            KZ = np.zeros_like(KX)
        elif labels == ('kx', 'kz'):
            KX, KZ = axes
            KY = np.zeros_like(KX)
        elif labels == ('ky', 'kz'):
            KY, KZ = axes
            KX = np.zeros_like(KY)

        # Energy
        E_k_2D = band_structure(KX, KY, KZ, E0_S1,  values_S1, concrete_interaction)
        #Plot Contour
        contour = axs[1, 2].contourf(axes[0], axes[1], E_k_2D, levels=50, cmap="viridis")
        contour_lines = axs[1, 2].contour(axes[0], axes[1], E_k_2D, levels=30, colors="red", linewidths=0.8)
        plt.clabel(contour_lines, inline=True, fontsize=5)

        axs[1,2].set_xlabel(r"$%s$" % labels[0])
        axs[1,2].set_ylabel(r"$%s$" % labels[1])
        axs[1,2].axhline(y=0, color="grey", linestyle="-")
        axs[1,2].axvline(x=0, color="grey", linestyle="-")

        if labels == ("kx", "ky"):
            axs[1,2].text(0, 0, r"$\Gamma$", fontsize=10, color="black", ha="center", va="center")
            axs[1,2].text(0, 1/2, r"$Z$", color="black", ha="center", va="center")
            axs[1,2].text(1/2, 0, r"$Y$", color="black", ha="center", va="center")
            axs[1,2].text(1/2, 1/2, r"$C$", color="black", ha="center", va="center")
   
        elif labels==("kx","kz"):
            axs[1,2].text(0, 0, r"$\Gamma$", fontsize=10, color="black", ha="center", va="center")
            axs[1,2].text(1/2, 0, r"$Y$", color="black", ha="center", va="center")
            axs[1,2].text(0, 1/2, r"$Z$", color="black", ha="center", va="center")
            axs[1,2].text(1/2, 1/2, r"$A0$", color="black", ha="center", va="center")
   
        elif labels==("ky","kz"):
            axs[1,2].text(0, 0, r"$\Gamma$", fontsize=10, color="black", ha="center", va="center")
            axs[1,2].text(1/2, 0, r"$Z$", color="black", ha="center", va="center")
            axs[1,2].text(0, 1/2, r"$B$", color="black", ha="center", va="center")
            axs[1,2].text(1/2, 1/2, r"$D$", color="black", ha="center", va="center")

        fig.colorbar(contour, ax=axs[1,2])
        plt.tight_layout()
        plt.show()
   
   
    elif choice=='3': #Orthorombic-P plot
        # To obtain k-points for 2D
        k_path = system_direction(vectors, choice, dim)
        kx, ky, kz = k_path[:, 0], k_path[:, 1], k_path[:, 2]
        # Detect which axes
        active_axes = list(np.where(np.any(np.array(vectors) != 0, axis=0))[0])
        if active_axes == [0, 1]:  # XY Plane
            k_distance = np.linspace(0, len(kx)-1, 5, dtype=int)
            k_labels = [r"$\Gamma$", "X", "S","Y",r"$\Gamma$"]
        elif active_axes == [0, 2]:  # XZ Plane
            k_distance = np.linspace(0, len(kx)-1, 5, dtype=int)
            k_labels = [r"$\Gamma$", "X", "U","Z", r"$\Gamma$"]
        elif active_axes == [1, 2]:  # YZ Plane
            k_distance = np.linspace(0, len(kx)-1, 5, dtype=int)
            k_labels = [r"$\Gamma$", "Y","T","Z",r"$\Gamma$"]

        fig, axs = plt.subplots(2, 3, figsize=(20, 12))
        get_plots(axs,kx,ky,kz,E0_S1,E0_T1T1,E0_S1_enhanced,E0_T1T1_enhanced,values_S1,values_T1T1,values_S1_enhanced,values_T1T1_enhanced,A_const,V_const,interactions,concrete_interaction,k_distance,k_labels)


        #Plot contour 2D
        axes, labels = contour_2D(vectors,choice)
        if labels == ('kx', 'ky'):
            KX, KY = axes
            KZ = np.zeros_like(KX)
        elif labels == ('kx', 'kz'):
            KX, KZ = axes
            KY = np.zeros_like(KX)
        elif labels == ('ky', 'kz'):
            KY, KZ = axes
            KX = np.zeros_like(KY)

        # Energy
        E_k_2D = band_structure(KX, KY, KZ, E0_S1,  values_S1, concrete_interaction)
        #Plot Contour
        contour = axs[1, 2].contourf(axes[0], axes[1], E_k_2D, levels=50, cmap="viridis")
        contour_lines = axs[1, 2].contour(axes[0], axes[1], E_k_2D, levels=30, colors="red", linewidths=0.8)
        plt.clabel(contour_lines, inline=True, fontsize=5)

        axs[1,2].set_xlabel(r"$%s$" % labels[0])
        axs[1,2].set_ylabel(r"$%s$" % labels[1])
        axs[1,2].axhline(y=0, color="grey", linestyle="-")
        axs[1,2].axvline(x=0, color="grey", linestyle="-")

        if labels == ("kx", "ky"):
            axs[1,2].text(0, 0, r"$\Gamma$", fontsize=10, color="black", ha="center", va="center")
            axs[1,2].text(0, 1/2, r"$Y$", color="black", ha="center", va="center")
            axs[1,2].text(1/2, 0, r"$X$", color="black", ha="center", va="center")
            axs[1,2].text(1/2, 1/2, r"$S$", color="black", ha="center", va="center")
   
        elif labels==("kx","kz"):
            axs[1,2].text(0, 0, r"$\Gamma$", fontsize=10, color="black", ha="center", va="center")
            axs[1,2].text(1/2, 0, r"$X$", color="black", ha="center", va="center")
            axs[1,2].text(0, 1/2, r"$Z$", color="black", ha="center", va="center")
            axs[1,2].text(1/2, 1/2, r"$U$", color="black", ha="center", va="center")
   
        elif labels==("ky","kz"):
            axs[1,2].text(0, 0, r"$\Gamma$", fontsize=10, color="black", ha="center", va="center")
            axs[1,2].text(1/2, 0, r"$Y$", color="black", ha="center", va="center")
            axs[1,2].text(0, 1/2, r"$Z$", color="black", ha="center", va="center")
            axs[1,2].text(1/2, 1/2, r"$T$", color="black", ha="center", va="center")

        fig.colorbar(contour, ax=axs[1,2])

        if labels == ('kx', 'ky'):
            KX, KY = axes
            KZ = np.zeros_like(KX)
            E_k_2D = band_structure(KX, KY, KZ, E0_S1,  values_S1, concrete_interaction)
            fig_3d=plt.figure(figsize=(12,6))
            ax3d=fig_3d.add_subplot(projection='3d')
            surf1 = ax3d.plot_surface(KX, KY, E_k_2D,
        cmap='rainbow')
        elif labels == ('kx', 'kz'):
            KX, KZ = axes
            KY = np.zeros_like(KX)
        elif labels == ('ky', 'kz'):
            KY, KZ = axes
            KX = np.zeros_like(KY)

        plt.tight_layout()
        plt.show()
   

    elif choice=='4': #Tetragonal plot
       # To obtain k-points for 2D
        k_path = system_direction(vectors, choice, dim)
        kx, ky, kz = k_path[:, 0], k_path[:, 1], k_path[:, 2]
        # Detect which axes
        active_axes = list(np.where(np.any(np.array(vectors) != 0, axis=0))[0])
        if active_axes == [0, 1]:  # XY Plane
            k_distance = np.linspace(0, len(kx)-1, 4, dtype=int)
            k_labels = [r"$\Gamma$", "X", "M",r"$\Gamma$"]
        elif active_axes == [0, 2]:  # XZ Plane
            k_distance = np.linspace(0, len(kx)-1, 5, dtype=int)
            k_labels = [r"$\Gamma$", "X", "R","Z", r"$\Gamma$"]
        elif active_axes == [1, 2]:  # YZ Plane
            k_distance = np.linspace(0, len(kx)-1, 3, dtype=int)
            k_labels = [r"$\Gamma$", "Z'",r"$\Gamma$"]

        fig, axs = plt.subplots(2, 3, figsize=(20, 12))
        get_plots(axs,kx,ky,kz,E0_S1,E0_T1T1,E0_S1_enhanced,E0_T1T1_enhanced,values_S1,values_T1T1,values_S1_enhanced,values_T1T1_enhanced,A_const,V_const,interactions,concrete_interaction,k_distance,k_labels)
        #Plot contour 2D
        axes, labels = contour_2D(vectors,choice)
        if labels == ('kx', 'ky'):
            KX, KY = axes
            KZ = np.zeros_like(KX)
        elif labels == ('kx', 'kz'):
            KX, KZ = axes
            KY = np.zeros_like(KX)
        elif labels == ('ky', 'kz'):
            KY, KZ = axes
            KX = np.zeros_like(KY)

        # Energy
        E_k_2D = band_structure(KX, KY, KZ, E0_S1,  values_S1, concrete_interaction)
        #Plot Contour
        contour = axs[1, 2].contourf(axes[0], axes[1], E_k_2D, levels=50, cmap="viridis")
        contour_lines = axs[1, 2].contour(axes[0], axes[1], E_k_2D, levels=30, colors="red", linewidths=0.8)
        plt.clabel(contour_lines, inline=True, fontsize=5)

        axs[1,2].set_xlabel(r"$%s$" % labels[0])
        axs[1,2].set_ylabel(r"$%s$" % labels[1])
        axs[1,2].axhline(y=0, color="grey", linestyle="-")
        axs[1,2].axvline(x=0, color="grey", linestyle="-")

        if labels == ("kx", "ky"):
            axs[1,2].text(0, 0, r"$\Gamma$", fontsize=10, color="white", ha="center", va="center")
            axs[1,2].text(1/2, 0, r"$X$", color="white", ha="center", va="center")
            axs[1,2].text(1/2, 1/2, r"$M$", color="black", ha="center", va="center")
   
        elif labels==("kx","kz"):
            axs[1,2].text(0, 0, r"$\Gamma$", fontsize=10, color="black", ha="center", va="center")
            axs[1,2].text(1/2, 0, r"$X$", color="black", ha="center", va="center")
            axs[1,2].text(1/2, 1/2, r"$R$", color="black", ha="center", va="center")
            axs[1,2].text(0, 1/2, r"$Z$", color="black", ha="center", va="center")
   
        elif labels==("ky","kz"):
            axs[1,2].text(0, 0, r"$\Gamma$", fontsize=10, color="black", ha="center", va="center")
            axs[1,2].text(0, 1/2, r"$Z$", color="black", ha="center", va="center")


        fig.colorbar(contour, ax=axs[1,2])
        plt.tight_layout()
        plt.show()
   
   
    elif choice == '5':  # Hexagonal-P
             # To obtain k-points for 2D
        k_path = system_direction(vectors, choice, dim)
        kx, ky, kz = k_path[:, 0], k_path[:, 1], k_path[:, 2]
        # Detect which axes
        active_axes = list(np.where(np.any(np.array(vectors) != 0, axis=0))[0])
        if active_axes == [0, 1]:  # XY Plane
            k_distance = np.linspace(0, len(kx)-1, 4, dtype=int)
            k_labels = [r"$\Gamma$", "K", "M",r"$\Gamma$"]
        elif active_axes == [0, 2]:  # XZ Plane
            k_distance = np.linspace(0, len(kx)-1, 5, dtype=int)
            k_labels = [r"$\Gamma$", "A", "L","M",r"$\Gamma$"]
        elif active_axes == [1, 2]:  # YZ Plane
            k_distance = np.linspace(0, len(kx)-1, 3, dtype=int)
            k_labels = [r"$\Gamma$", "A",r"$\Gamma$"]

        fig, axs = plt.subplots(2, 3, figsize=(20, 12))
        get_plots(axs,kx,ky,kz,E0_S1,E0_T1T1,E0_S1_enhanced,E0_T1T1_enhanced,values_S1,values_T1T1,values_S1_enhanced,values_T1T1_enhanced,A_const,V_const,interactions,concrete_interaction,k_distance,k_labels)
        #Plot contour 2D
        axes, labels = contour_2D(vectors,choice)
        if labels == ('kx', 'ky'):
            KX, KY = axes
            KZ = np.zeros_like(KX)
        elif labels == ('kx', 'kz'):
            KX, KZ = axes
            KY = np.zeros_like(KX)
        elif labels == ('ky', 'kz'):
            KY, KZ = axes
            KX = np.zeros_like(KY)

        # Energy
        E_k_2D = band_structure(KX, KY, KZ, E0_S1,  values_S1_enhanced, concrete_interaction)
        #Plot Contour
        contour = axs[1, 2].contourf(axes[0], axes[1], E_k_2D, levels=50, cmap="viridis")
        contour_lines = axs[1, 2].contour(axes[0], axes[1], E_k_2D, levels=30, colors="red", linewidths=0.8)
        plt.clabel(contour_lines, inline=True, fontsize=5)

        axs[1,2].set_xlabel(r"$%s$" % labels[0])
        axs[1,2].set_ylabel(r"$%s$" % labels[1])
        axs[1,2].axhline(y=0, color="grey", linestyle="-")
        axs[1,2].axvline(x=0, color="grey", linestyle="-")

        if labels == ("kx", "ky"):
            axs[1,2].text(0, 0, r"$\Gamma$", fontsize=10, color="black", ha="center", va="center")
            axs[1,2].text(1/2, 0, r"$M$", color="black", ha="center", va="center")
            axs[1,2].text(2/3, 1/3, r"$K$", color="black", ha="center", va="center")
   
        elif labels==("kx","kz"):
            axs[1,2].text(0, 0, r"$\Gamma$", fontsize=10, color="black", ha="center", va="center")
            axs[1,2].text(1/2, 0, r"$M$", color="black", ha="center", va="center")
            axs[1,2].text(1/2, 1/2, r"$L$", color="black", ha="center", va="center")
            axs[1,2].text(0, 1/2, r"$A$", color="black", ha="center", va="center")
       
        elif labels==("ky","kz"):
            axs[1,2].text(0, 0, r"$\Gamma$", fontsize=10, color="black", ha="center", va="center")
            axs[1,2].text(0, 1/2, r"$A$", color="black", ha="center", va="center")



        fig.colorbar(contour, ax=axs[1,2])
        plt.tight_layout()
        plt.show()

   
    elif choice=='6': #Cubic-P plot
        # To obtain k-points for 2D
        k_path = system_direction(vectors, choice, dim)
        kx, ky, kz = k_path[:, 0], k_path[:, 1], k_path[:, 2]
        # Detect which axes
        active_axes = list(np.where(np.any(np.array(vectors) != 0, axis=0))[0])
        if active_axes == [0, 1]:  # XY Plane
            k_distance = np.linspace(0, len(kx)-1, 4, dtype=int)
            k_labels = [r"$\Gamma$", "X", "M",r"$\Gamma$"]

        fig, axs = plt.subplots(2, 3, figsize=(20, 12))
        get_plots(axs,kx,ky,kz,E0_S1,E0_T1T1,E0_S1_enhanced,E0_T1T1_enhanced,values_S1,values_T1T1,values_S1_enhanced,values_T1T1_enhanced,A_const,V_const,interactions,concrete_interaction,k_distance,k_labels)
        #Plot contour 2D
        axes, labels = contour_2D(vectors,choice)
        if labels == ('kx', 'ky'):
            KX, KY = axes
            KZ = np.zeros_like(KX)

        # Energy
        E_k_2D = band_structure(KX, KY, KZ, E0_S1,  values_S1_enhanced, concrete_interaction)
        #Plot Contour
        contour = axs[1, 2].contourf(axes[0], axes[1], E_k_2D, levels=50, cmap="viridis")
        contour_lines = axs[1, 2].contour(axes[0], axes[1], E_k_2D, levels=30, colors="red", linewidths=0.8)
        plt.clabel(contour_lines, inline=True, fontsize=5)

        axs[1,2].set_xlabel(r"$%s$" % labels[0])
        axs[1,2].set_ylabel(r"$%s$" % labels[1])
        axs[1,2].axhline(y=0, color="grey", linestyle="-")
        axs[1,2].axvline(x=0, color="grey", linestyle="-")

        if labels == ("kx", "ky"):
            axs[1,2].text(0, 0, r"$\Gamma$", fontsize=10, color="white", ha="center", va="center")
            axs[1,2].text(0, 1/2, r"$X$", color="black", ha="center", va="center")
            axs[1,2].text(1/2, 1/2, r"$M$", color="black", ha="center", va="center")


        fig.colorbar(contour, ax=axs[1,2])
        plt.tight_layout()
        plt.show()
   


elif dim==3:
    if choice=="1": #Triclinic-P
        # To obtain k-points for 3D
        k_path = system_direction(vectors, choice, dim)
        kx, ky, kz = k_path[:, 0], k_path[:, 1], k_path[:, 2]
        k_distance = np.linspace(0, len(kx)-1, 10, dtype=int)
        k_labels = [r"$\Gamma$", "X","V","Y","T","R","U","Z",r"$\Gamma$"]

        fig, axs = plt.subplots(2, 3, figsize=(20, 12))
        get_plots(axs,kx,ky,kz,E0_S1,E0_T1T1,E0_S1_enhanced,E0_T1T1_enhanced,values_S1,values_T1T1,values_S1_enhanced,values_T1T1_enhanced,A_const,V_const,interactions,concrete_interaction,k_distance,k_labels)
        fig.delaxes(axs[1, 2])
        plt.tight_layout()
        plt.show()

    elif choice=="2": #Monoclinic-P
        # To obtain k-points for 3D
        k_path = system_direction(vectors, choice, dim)
        kx, ky, kz = k_path[:, 0], k_path[:, 1], k_path[:, 2]
        k_distance = np.linspace(0, len(kx)-1, 10, dtype=int)
        k_labels = [r"$\Gamma$", "B","D","Z","C","E0","Y","A0",r"$\Gamma$"]

        fig, axs = plt.subplots(2, 3, figsize=(20, 12))
        get_plots(axs,kx,ky,kz,E0_S1,E0_T1T1,E0_S1_enhanced,E0_T1T1_enhanced,values_S1,values_T1T1,values_S1_enhanced,values_T1T1_enhanced,A_const,V_const,interactions,concrete_interaction,k_distance,k_labels)
        fig.delaxes(axs[1, 2])
        plt.tight_layout()
        plt.show()

    elif choice=="3": #Orthorombic-P
        # To obtain k-points for 3D
        k_path = system_direction(vectors, choice, dim)
        kx, ky, kz = k_path[:, 0], k_path[:, 1], k_path[:, 2]
        k_distance = np.linspace(0, len(kx)-1, 10, dtype=int)
        k_labels = [r"$\Gamma$", "X","S","Y",r"$\Gamma$", "Z","U","R","T","Z"]

        fig, axs = plt.subplots(2, 3, figsize=(20, 12))
        get_plots(axs,kx,ky,kz,E0_S1,E0_T1T1,E0_S1_enhanced,E0_T1T1_enhanced,values_S1,values_T1T1,values_S1_enhanced,values_T1T1_enhanced,A_const,V_const,interactions,concrete_interaction,k_distance,k_labels)
        fig.delaxes(axs[1, 2])
        plt.tight_layout()
        plt.show()

   
    elif choice=="4": #Tetragonal-P
        # To obtain k-points for 3D
        k_path = system_direction(vectors, choice, dim)
        kx, ky, kz = k_path[:, 0], k_path[:, 1], k_path[:, 2]
        k_distance = np.linspace(0, len(kx)-1, 7, dtype=int)
        k_labels = [r"$\Gamma$", "X","M","A","R","Z",r"$\Gamma$"]

        fig, axs = plt.subplots(2, 3, figsize=(20, 12))
        get_plots(axs,kx,ky,kz,E0_S1,E0_T1T1,E0_S1_enhanced,E0_T1T1_enhanced,values_S1,values_T1T1,values_S1_enhanced,values_T1T1_enhanced,A_const,V_const,interactions,concrete_interaction,k_distance,k_labels)
        fig.delaxes(axs[1, 2])
        plt.tight_layout()
        plt.show()



    elif choice=="5": #Hexagonal
        # To obtain k-points for 3D
        k_path = system_direction(vectors, choice, dim)
        kx, ky, kz = k_path[:, 0], k_path[:, 1], k_path[:, 2]
        k_distance = np.linspace(0, len(kx)-1, 7, dtype=int)
        k_labels = [r"$\Gamma$", "K","M","L","H","A",r"$\Gamma$"]

        fig, axs = plt.subplots(2, 3, figsize=(20, 12))
        get_plots(axs,kx,ky,kz,E0_S1,E0_T1T1,E0_S1_enhanced,E0_T1T1_enhanced,values_S1,values_T1T1,values_S1_enhanced,values_T1T1_enhanced,A_const,V_const,interactions,concrete_interaction,k_distance,k_labels)
        fig.delaxes(axs[1, 2])
        plt.tight_layout()
        plt.show()

    elif choice=="6": #Cubic-P
        # To obtain k-points for 3D
        k_path = system_direction(vectors, choice, dim)
        kx, ky, kz = k_path[:, 0], k_path[:, 1], k_path[:, 2]
        k_distance = np.linspace(0, len(kx)-1, 5, dtype=int)
        k_labels = [r"$\Gamma$", "X","M","R",r"$\Gamma$"]

        fig, axs = plt.subplots(2, 3, figsize=(20, 12))
        get_plots(axs,kx,ky,kz,E0_S1,E0_T1T1,E0_S1_enhanced,E0_T1T1_enhanced,values_S1,values_T1T1,values_S1_enhanced,values_T1T1_enhanced,A_const,V_const,interactions,concrete_interaction,k_distance,k_labels)
        fig.delaxes(axs[1, 2])
        plt.tight_layout()
        plt.show()

   
    elif choice=="7": #Cubic-I
        # To obtain k-points for 3D
        k_path = system_direction(vectors, choice, dim)
        kx, ky, kz = k_path[:, 0], k_path[:, 1], k_path[:, 2]
        k_distance = np.linspace(0, len(kx)-1, 5, dtype=int)
        k_labels = [r"$\Gamma$", "N","H","P",r"$\Gamma$"]

        fig, axs = plt.subplots(2, 3, figsize=(20, 12))
        get_plots(axs,kx,ky,kz,E0_S1,E0_T1T1,E0_S1_enhanced,E0_T1T1_enhanced,values_S1,values_T1T1,values_S1_enhanced,values_T1T1_enhanced,A_const,V_const,interactions,concrete_interaction,k_distance,k_labels)
        fig.delaxes(axs[1, 2])
        plt.tight_layout()
        plt.show()

   
    elif choice=="8": #Cubic-F
       # To obtain k-points for 3D
        k_path = system_direction(vectors, choice, dim)
        kx, ky, kz = k_path[:, 0], k_path[:, 1], k_path[:, 2]
        k_distance = np.linspace(0, len(kx)-1, 10, dtype=int)
        k_labels = [r"$\Gamma$", "X","W","K",r"$\Gamma$","L","U","W","L","K"]

        fig, axs = plt.subplots(2, 3, figsize=(20, 12))
        get_plots(axs,kx,ky,kz,E0_S1,E0_T1T1,E0_S1_enhanced,E0_T1T1_enhanced,values_S1,values_T1T1,values_S1_enhanced,values_T1T1_enhanced,A_const,V_const,interactions,concrete_interaction,k_distance,k_labels)
        fig.delaxes(axs[1, 2])
        plt.tight_layout()
        plt.show()