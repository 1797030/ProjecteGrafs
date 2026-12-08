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
    max_attempts = iterations * 50 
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
        ref_distance = nx.average_shortest_path_length(largest_CC_graph(G)) # de la major component


    for group in itertools.combinations(node_list, grouping_size):
        H = G.copy()
        H.remove_nodes_from(group) # elimina nodes del grup

        new_distance = average_distance(H, iterations) # calcula distancia

        del_impact[group] = new_distance - ref_distance

    # ----------------- END OF FUNCTION --------------------- #
    return del_impact

if __name__ == "__main__":

    # ------- IMPLEMENT HERE THE MAIN FOR THIS SESSION ------- #
    import time
    start_time = time.time()

    G1=nx.read_graphml('Ecoli_TRN.graphml')

    # ---------- APARTAT A ----------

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
    for iteracions in [10, 100, 1000, 10000, 100000]:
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
        

    print("APARTAT B")
    largest_cc = largest_CC_graph(G1.to_undirected())
    tfs_lcc = [n for n in largest_cc.nodes() if largest_cc.nodes[n].get('ntype') == 'TF']

    dist_inicial = nx.average_shortest_path_length(largest_cc)
    impactes = deletion_impact(largest_cc, tfs_lcc, grouping_size=1, iterations=2000)
    
    top10_impacte = sorted(impactes.items(), key=lambda x: x[1], reverse=True)[:10]

    print(f"Distància mitjana inicial (LCC): {dist_inicial:.4f}\n")
    print(f"{'Locus tag':<10} {'Nom':<8} {'Nova dist. mitjana':<20} {'Increment (+)'}")
    for (locus,), diff in top10_impacte:
        nom = largest_cc.nodes[locus].get('name', 'N/A')
        nova_dist = dist_inicial + diff
        print(f"{locus:<10} {nom:<8} {nova_dist:<20.4f} {diff:+.4f}")
    
    print("APARTAT C")
    # Ordenem les TF pel seu impacte individual i triem les 30 primeres.
    top30_tfs = [
        group[0] for group, _ in
        sorted(impactes.items(), key=lambda item: item[1], reverse=True)[:30]
    ]

    # Provem totes les parelles amb la funció ja definida més amunt.
    impactes_parelles = deletion_impact(
        largest_cc, top30_tfs, grouping_size=2, iterations=2000
    )
    top5_parelles = sorted(
        impactes_parelles.items(), key=lambda item: item[1], reverse=True
    )[:5]

    print('\nTop 5 de parelles de TF')
    print(f"{'TF 1':<18} {'TF 2':<18} {'Nova distància':<17} {'Increment'}")
    for (tf1, tf2), diff in top5_parelles:
        name1 = largest_cc.nodes[tf1].get('name', 'N/A')
        name2 = largest_cc.nodes[tf2].get('name', 'N/A')
        print(f"{name1 + ' (' + tf1 + ')':<18} "
              f"{name2 + ' (' + tf2 + ')':<18} "
              f"{dist_inicial + diff:<17.4f} {diff:+.4f}")

    
    print("--- %s seconds ---" % (time.time() - start_time))
    # ------------------- END OF MAIN ------------------------ #

