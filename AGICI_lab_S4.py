# -*- coding: utf-8 -*-

import networkx as nx
import random
import itertools


# ------- IMPLEMENT HERE ANY AUXILIARY FUNCTIONS NEEDED ------- #




# --------------- END OF AUXILIARY FUNCTIONS ------------------ #

def largest_CC_graph(G : nx.Graph) -> nx.Graph:
    '''Generate the largest connected component graph.

    Parameters
    ----------
    - param: G : Networkx graph
        Graph to analyze
    - return: Networkx graph
        The graph corresponding to the largest connected component in G
    '''
        
    #we copy the graph, to generate the network
    H = G.copy()
    
    #we obtain the largest connected component
    largest_cc = max(nx.connected_components(G), key=len)
    
    #we iterate over G, removing from H the corresponding nodes that are
    #not in the largest connected component
    for node in G.nodes():
        if node not in largest_cc:
            H.remove_node(node)
            
    return H


def average_distance(G : nx.Graph, iterations: int) -> float:
    '''Estimate the average distance in the input graph.

    Parameters
    ----------
    - param: G : Networkx graph
        Graph to analyze
    - param: iterations : int
        Number of iterations to perform
    - return: float
        The estimated average distance in G
    '''

    avg_distance = None
    # ------- IMPLEMENT HERE THE BODY OF THE FUNCTION ------- #
    nodes = list(G.nodes())
    if len(nodes) < 2 or iterations <= 0: # si te menys de dos nodes no es poden formar parelles
        return 0.0

    total_dist = 0 # per sumar distancies trobades
    valid_iters = 0 # per comptar el nombre de parelles valides portem
    max_attempts = iterations * 50 # limit per evitar quedar-se atrapat en un bucle infinit si el graf estigués totalment desconnectat.
    attempts = 0

    while valid_iters < iterations and attempts < max_attempts:
        attempts += 1
        u, v = random.sample(nodes, 2) # esccull dos nodes aleatoris
        if nx.has_path(G, u, v): # si estan conectats
            total_dist += nx.shortest_path_length(G, u, v) # calcula la longitud del camí més curt i la suma a la dostancia 
            valid_iters += 1

    if valid_iters > 0:
        avg_distance = total_dist / valid_iters
    else:
        avg_distance = 0.0

    # ----------------- END OF FUNCTION --------------------- #

    return avg_distance

def deletion_impact(G : nx.Graph, node_list: list, \
                    grouping_size: int, iterations: int) -> dict:
    '''Assess the impact of node deletions on the graph average distance.

    Parameters
    ----------
    - param: G : Networkx graph
        Graph to analyze
    - param: node_list : list
        List of nodes to delete from the network
    - param: grouping_size : list
        The size of the groupings among nodes in the list
    - param: iterations : int
        Number of iterations to perform for average distance
    - return: dict
        Dictionary with grouping node names tuples as keys and differential
        average distance as values.
    '''

    del_impact = {}
    # ------- IMPLEMENT HERE THE BODY OF THE FUNCTION ------- #

    if nx.is_connected(G):
        ref_distance = nx.average_shortest_path_length(G)
    else:
        ref_distance = nx.average_shortest_path_length(largest_CC_graph(G))


    for group in itertools.combinations(node_list, grouping_size):
        H = G.copy()
        H.remove_nodes_from(group)

        new_distance = average_distance(H, iterations)

        del_impact[group] = new_distance - ref_distance

    # ----------------- END OF FUNCTION --------------------- #
    return del_impact

if __name__ == "__main__":

    # ------- IMPLEMENT HERE THE MAIN FOR THIS SESSION ------- #
    import time
    start_time = time.time()

    G1=nx.read_graphml('Ecoli_TRN.graphml')

    # ---------- APARTAT A ----------
    random.seed(42) # llavor fixa perquè els resultats siguin reproduïbles

    # Graf subjacent (no dirigit) de la xarxa sense operons i la seva component
    # connexa més gran. Els self-loops no afecten les distàncies
    G_und = G1.to_undirected()
    G_und.remove_edges_from(list(nx.selfloop_edges(G_und)))
    lcc = largest_CC_graph(G_und)

    n = lcc.number_of_nodes()
    n_parelles = n * (n - 1) // 2

    # Valor de referència (exacte)
    t0 = time.time()
    dist_ref = nx.average_shortest_path_length(lcc)
    temps_ref = time.time() - t0

    print('\nAPARTAT A')
    print('LCC -> Nodes:', n, '| Arestes:', lcc.number_of_edges(),
          '| Parelles de nodes:', n_parelles)
    print('Distància mitjana exacta:', round(dist_ref, 5),
          '| Temps:', round(temps_ref, 2), 's')

    # Repetim cada prova 20 vegades, perquè una sola estimació pot encertar
    # per casualitat
    repeticions = 20

    print('Iter.   Mitjana  Error mitjà  Error màx  <0.01  <0.005  Temps (s)  Speed-up')
    for iteracions in [10, 100, 1000, 10000]:
        t0 = time.time()
        errors = []
        suma = 0
        for _ in range(repeticions):
            estimacio = average_distance(lcc, iteracions)
            suma += estimacio
            errors.append(abs(estimacio - dist_ref))
        temps = (time.time() - t0) / repeticions

        dins_01 = sum(1 for e in errors if e < 0.01)
        dins_005 = sum(1 for e in errors if e < 0.005)

        print(f"{iteracions:<7} {suma / repeticions:<8.4f} "
              f"{sum(errors) / repeticions:<12.4f} {max(errors):<10.4f} "
              f"{dins_01:>2}/{repeticions}  {dins_005:>2}/{repeticions}   "
              f"{temps:<10.2f} {n_parelles / iteracions:.1f}x")

    '''
    RESPOSTES A LES PREGUNTES DE L'APARTAT A

    1. Proves realitzades
       LCC de la xarxa sense operons: 1806 nodes, 3403 arestes (sense self-loops).
       Distància mitjana exacta (average_shortest_path_length): 3.42945 (4.53 s).
       20 repeticions per cada nombre d'iteracions, amb llavor 42:

       Iter.   Mitjana  Error mitjà  Error màx  <0.01  <0.005  Temps (s)  Speed-up
       100     3.4325   0.0787       0.2005      1/20   1/20   0.01       16299.1x
       1000    3.4403   0.0224       0.0445      5/20   3/20   0.09       1629.9x
       5000    3.4309   0.0108       0.0345     10/20   5/20   0.42       326.0x
       10000   3.4321   0.0070       0.0201     15/20   9/20   0.79       163.0x
       35000   3.4292   0.0061       0.0133     17/20   9/20   2.69       46.6x
       135000  3.4305   0.0020       0.0053     20/20  19/20   10.47      12.1x

       (Error = |estimació - valor exacte|; <0.01 i <0.005 compten les repeticions
       amb un error inferior; el temps és el d'una sola estimació.)

    2. Quantes iteracions calen per obtenir una bona aproximació (dos decimals)?
       - Unes 35000 si acceptem un error inferior a 0.01: ho compleixen 17 de les
         20 proves, i l'error màxim és 0.013. Amb 10000 ho compleixen 15 de 20.
       - Unes 135000 si volem un error inferior a 0.005 (mitja unitat del segon
         decimal): ho compleixen 19 de 20 proves.
       - És coherent amb la teoria: l'error típic és sigma/sqrt(N), on sigma = 0.932
         és la desviació estàndard de les distàncies. Amb un 95% de confiança
         (1.96*sigma/sqrt(N)) calen N = 33400 per a 0.01 i N = 133600 per a 0.005.
         Reduir l'error a la meitat demana, per tant, 4 vegades més iteracions.

    3. Quin és el speed-up teòric?
       - El graf té n(n-1)/2 = 1806*1805/2 = 1629915 parelles de nodes.
       - Amb 35000 iteracions calculem 1629915/35000 = 46.6 vegades menys camins mínims.
         Amb 135000, 12.1 vegades menys.
       - Si es compten les parelles ordenades (n(n-1) = 3259830, que són les que
         recorre NetworkX), els valors es dupliquen: 93.1x i 24.1x.
       - A la pràctica el guany és menor: 2.69 s contra 4.53 s (1.7x) amb 35000
         iteracions, i amb 135000 és més lent que el càlcul exacte (10.47 s).
         NetworkX fa un sol BFS per node (1806 en total), que dona alhora les
         distàncies a tots els altres, mentre que nosaltres fem una cerca per parella.
    '''

    print("--- %s seconds ---" % (time.time() - start_time))
    # ------------------- END OF MAIN ------------------------ #

