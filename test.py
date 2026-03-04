
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

# NEDENFOR ER AMANDA OG CORNELIA SIN KODE (CHATGPT):

Nx = 100

x_axis = np.arange(-2*Nx, 2*Nx)

def _safe_exp(x):
    # Hindrer overflow i exp
    return np.exp(np.clip(x, -700, 700))

def p_pos(x, V, beta_k, alfa, Nx):
    if V == "V1":
        if alfa <= 0 or alfa >= 1:
            raise ValueError("alfa må være i intervallet (0,1)")

        if 0 < x <= alfa*Nx:
            a = beta_k/(alfa*Nx)
            return 1/(1 + _safe_exp(2*a) + _safe_exp(a))

        elif -(1-alfa)*Nx < x <= 0:
            b = beta_k/((1-alfa)*Nx)
            return 1/(1 + _safe_exp(-2*b) + _safe_exp(-b))

        else:
            return 0.0

    elif V == "V2":
        return 0.5


def p_neg(x, V, beta_k, alfa, Nx):
    if V == "V1":
        if alfa <= 0 or alfa >= 1:
            raise ValueError("alfa må være i intervallet (0,1)")

        if 0 < x <= alfa*Nx:
            a = beta_k/(alfa*Nx)
            return 1/(1 + _safe_exp(-2*a) + _safe_exp(-a))

        elif -(1-alfa)*Nx < x <= 0:
            b = beta_k/((1-alfa)*Nx)
            return 1/(1 + _safe_exp(2*b) + _safe_exp(b))

        else:
            return 0.0

    elif V == "V2":
        return 0.5



def V1(x, k, alfa, Nx):
    if not (0 < alfa < 1):
        raise ValueError("alfa må være i intervallet (0,1)")

    x = np.asarray(x)
    V = np.zeros_like(x, dtype=float)

    mask_pos = (0 < x) & (x <= alfa * Nx)
    mask_neg = (-(1 - alfa) * Nx < x) & (x <= 0)

    V[mask_pos] = k * x[mask_pos] / (alfa * Nx)
    V[mask_neg] = -k * x[mask_neg] / ((1 - alfa) * Nx)

    return V
    

# EMILIE SIN DEL BEGYNNER HER:
import numpy as np

molekyl_størrelse = 4
beta_k = 1000
alfa = 0.2
time_period = 40
Nx = 50
antall_plasser = 8*Nx
antall_molekyler = 10
antall_steg = 100*time_period

def distance_ok(array_med_partikkelposisjoner): 
    q = np.where(array_med_partikkelposisjoner == 1) #Finner posisjonene
    distanser = np.diff(q[0]) #Finner avstandene mellom 1ere i lista
    for_nære = np.any(distanser < molekyl_størrelse + 1) # Sjekker om noen er for nære

    #Sjekker antallet molekyler:
    antall = np.sum(array_med_partikkelposisjoner)

    # WRAP AROUND! (om de er for nære på endene)
    zero_counter_at_ends = 0
    for element in reversed(array_med_partikkelposisjoner): # Går gjennom de bakerste nullene
        if element == 1:
            break
        zero_counter_at_ends +=1
    
    for element in array_med_partikkelposisjoner: # Går gjennom de første nullene
        if element == 1:
            break
        zero_counter_at_ends +=1

    if for_nære or zero_counter_at_ends < molekyl_størrelse or antall != antall_molekyler:
        return False # Hvis for nære
    return True # Hvis OK avstander

def take_a_step(random_order, new_positions_array, indices, time_step):
    if (time_step // time_period) % 2 == 0:
        V = "V1"
    else:
        V = "V2"

    p_pos_array = [p_pos(indice, V, beta_k, alfa, Nx) for indice in indices]
    p_neg_array = [p_neg(indice, V, beta_k, alfa, Nx) for indice in indices] 

    for elm in random_order: # elm = tilfeldig index der det finnes en partikkel i old_position_array
        pos = elm # posisjonen der en partikkel er = det randome tallet (tror jeg) før stod det pos = old_position_array[elm] (som gir jo verdien 1?)
        ny_pos = pos # bare initialiserer den så den har en verdi 
        tilfeldig_tall = np.random.random()

        if tilfeldig_tall <= p_neg_array[elm]: #vi går til venstre
            if pos == 0: #hvis man er på kanten
                ny_pos = len(new_positions_array) - 1 
            else: #hvis man ikke er på kanten
                ny_pos = pos - 1   

        elif tilfeldig_tall > (1 - p_pos_array[elm]): # vi går til høyre
            if pos == len(new_positions_array) - 1: #hvis man er på kanten
                ny_pos = 0
            else: #hvis man ikke er på kanten
                ny_pos = pos + 1   

        if new_positions_array[ny_pos] != 1: # Hvis det ikke allerede er en partikkel på ny_pos                      
            new_positions_array[pos] = 0          # Gammel posisjon blir 0
            new_positions_array[ny_pos] = 1       # Ny posisjon blir 1

        if not distance_ok(new_positions_array): #hvis partiklene ble flyttet for nærme hverandre
            new_positions_array[pos] = 1 # bytt tilbake til original stilling
            new_positions_array[ny_pos] = 0

    return new_positions_array

    
def hardcore_repulsion(antall_steg, antall_molekyler, antall_plasser):
    position_liste = [] 
    
    molekyl_plasser = np.zeros(antall_plasser)
    indices = np.arange(0, antall_plasser, 1)

    #initiell plassering
    molekyl_plasser[np.random.choice(antall_plasser, antall_molekyler, replace=False)] = 1

    while not distance_ok(molekyl_plasser): # Sjekker om plasseringen var OK
        molekyl_plasser[indices] = 0 # Resetter plasseringen dersom den var ulovlig
        molekyl_plasser[np.random.choice(antall_plasser, antall_molekyler, replace=False)] = 1 # Plassere molekyler på nytt hvis det trengs

    position_liste.append(molekyl_plasser.copy())

    for time_step in range(antall_steg):
        posisjoner = np.where(molekyl_plasser == 1)[0]   # gir liste av indexer der det fins partikler [4,7,10]

        order = np.random.permutation(posisjoner)      # lager tilfeldig rekkefølge av indeksene, eks: [10, 4, 7] 

        molekyl_plasser = take_a_step(order, molekyl_plasser ,indices, time_step) #her tar vi et tidssteg der alle partikler flytter seg
        position_liste.append(molekyl_plasser.copy())

    return position_liste #liste med arrays på formen [array(1,0,1,0,0,1), array(0,1,1,0,0,1)] der 1ere er molekyler

position_matrise = hardcore_repulsion(antall_steg, antall_molekyler, antall_plasser)



