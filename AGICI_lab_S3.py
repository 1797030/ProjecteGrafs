# -*- coding: utf-8 -*-

from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
import csv
import networkx as nx
import matplotlib.pyplot as plt
import numpy as np


# ------- IMPLEMENT HERE ANY AUXILIARY FUNCTIONS NEEDED ------- #




# --------------- END OF AUXILIARY FUNCTIONS ------------------ #

def degree_distribution(G: nx.DiGraph, degree_type: str, \
                        node_type: str, bestN: int) -> tuple:
    '''Compute the in-, out- or general degree distribution.

    Parameters
    ----------
    - param: G : Networkx graph
        Graph to analyze
    - param: degree_type : str
        Type of degree to compute ('in', 'out', 'general')
    - param: node_type : str
        Type of nodes on which we report degrees ('TF', 'TG', 'all').
        Degrees are measured in the full graph, then filtered by node type.
    - param: bestN : int
        Maximum number of nodes to include in the ranking (non-negative).

    - return: list
        list where element k is the number of selected nodes with degree k
    - return: dict
        dictionary with node names as keys and their degrees as values
        for the top N nodes in the degree distribution
    '''

    deg_freq, bestN_degrees = [], {}

    # ------- IMPLEMENT HERE THE BODY OF THE FUNCTION ------- #

    degree_views = {
        'in': G.in_degree,
        'out': G.out_degree,
        'general': G.degree,
    }

    nodes = [node for node, data in G.nodes(data=True)
             if node_type == 'all' or data.get('ntype') == node_type]
    degrees = dict(degree_views[degree_type](nodes))

    if degrees:
        deg_freq = [0] * (max(degrees.values()) + 1)
        for degree in degrees.values():
            deg_freq[degree] += 1

    ranking = sorted(degrees.items(), key=lambda item: item[1], reverse=True)
    for node, degree in ranking[:bestN]:
        name = G.nodes[node].get('name') or node
        bestN_degrees[name] = degree

    # ----------------- END OF FUNCTION --------------------- #

    return deg_freq, bestN_degrees


def largest_CC_graph(G : nx.Graph) -> nx.Graph: 

    '''Generate the largest connected component graph.
    For directed graphs, use weak connectivity and preserve edge directions.

 

    Parameters 

    ---------- 

    - param: G : Networkx graph 

        Graph to analyze 

    - return: Networkx graph 

        the graph corresponding to the largest connected component in G 

    ''' 

    # ------- IMPLEMENT HERE THE BODY OF THE FUNCTION ------- # 

    if G.is_directed():
        components = nx.weakly_connected_components(G)
    else:
        components = nx.connected_components(G)

    largest_component = max(components, key=len, default=set())
    return G.subgraph(largest_component).copy()

    # ----------------- END OF FUNCTION --------------------- # 
def plot_degree_dist(title, deg_freqs,log_scale):
    plt.title(title)
    x_labels = [d for d in range(len(deg_freqs))]
    if log_scale:
        plt.xlabel('Log-Degree')
        plt.ylabel('Log-Count')
        plt.bar(np.log(x_labels), np.log(deg_freqs), edgecolor='black')
    else:
        plt.xlabel('Degree')
        plt.ylabel('Count')
        plt.bar(x_labels, deg_freqs, log= False, edgecolor='black')
    plt.show()
if __name__ == "__main__":
    # ------- IMPLEMENT HERE THE MAIN FOR THIS SESSION ------- #
    import time
    start_time = time.time()

    G1=nx.read_graphml('Ecoli_TRN.graphml')
    G2=nx.read_graphml('Ecoli_operon_TRN.graphml')
    

    #-------------------------------------
    #implement here your analysis pipeline
    #-------------------------------------

    networks = [('Sense operons', G1), ('Amb operons', G2)]

    for name, G in networks:
        order = G.number_of_nodes()
        size = G.number_of_edges()
        num_tfs = sum(data.get('ntype') == 'TF' for _, data in G.nodes(data=True))
        num_tgs = sum(data.get('ntype') == 'TG' for _, data in G.nodes(data=True))
        largest_CC = largest_CC_graph(G)

        print(f'\n{name}')
        print(f'Ordre (nodes): {order}')
        print(f'Tamany (arestes): {size}')
        print(f'TFs: {num_tfs}')
        print(f'TGs: {num_tgs}')
        print(f'Component connexa més gran: '
              f'{largest_CC.number_of_nodes()} nodes, '
              f'{largest_CC.number_of_edges()} arestes')

    for degree_type in ['in', 'out', 'general']:
        for name, G in networks:
            frequencies, _ = degree_distribution(G, degree_type, 'all', 0)
            plt.figure(figsize=(8, 5))
            plot_degree_dist(f'{name} - Grau {degree_type}', frequencies, True)

    print("--- %s seconds ---" % (time.time() - start_time))

    # ------------------- END OF MAIN ------------------------ #

