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

    ...

    print("--- %s seconds ---" % (time.time() - start_time))
    # ------------------- END OF MAIN ------------------------ #

