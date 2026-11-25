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
        bestN_degrees[node] = degree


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

    G1 = nx.read_graphml('Ecoli_TRN.graphml')
    G2 = nx.read_graphml('Ecoli_operon_TRN.graphml')

    #-------------------------------------
    #implement here your analysis pipeline
    #-------------------------------------

    # ---------- APARTAT A ----------
    xarxes = [('Sense operons', G1), ('Amb operons', G2)]

    for nom, G in xarxes:
        n_nodes = G.number_of_nodes()
        n_arestes = G.number_of_edges()
        tfs = 0
        tgs = 0
        for node, dades in G.nodes(data=True):
            if dades.get('ntype') == 'TF':
                tfs += 1
            elif dades.get('ntype') == 'TG':
                tgs += 1

        lcc = largest_CC_graph(G)
        lcc_und = lcc.to_undirected()

        print('\n' + nom)
        print('Nodes:', n_nodes)
        print('Arestes:', n_arestes)
        print('TFs:', tfs, '| TGs:', tgs)
        print('LCC:', lcc.number_of_nodes(), 'nodes,', lcc.number_of_edges(), 'arestes')
        print('Densitat:', round(nx.density(G), 6))
        print('Components dèbilment connexes:', nx.number_weakly_connected_components(G))
        print('Clustering mitjà:', round(nx.average_clustering(G.to_undirected()), 4))
        print('Transitivitat:', round(nx.transitivity(G.to_undirected()), 4))
        print('Reciprocitat:', round(nx.reciprocity(G), 4))
        print('Self-loops:', nx.number_of_selfloops(G))
        print('Camí mitjà (LCC):', round(nx.average_shortest_path_length(lcc_und), 3))
        print('Diàmetre (LCC):', nx.diameter(lcc_und))

    # distribucions de grau (in, out, general) per les dues xarxes
    for tipus in ['in', 'out', 'general']:
        for nom, G in xarxes:
            freq, _ = degree_distribution(G, tipus, 'all', 0)
            plt.figure(figsize=(8, 5))
            plot_degree_dist(nom + ' - grau ' + tipus, freq, True)

    # ---------- APARTAT B ----------
    freq_sense, _ = degree_distribution(G1, 'in', 'all', 0)
    freq_amb, _ = degree_distribution(G2, 'in', 'all', 0)

    # les dues llistes han de tenir la mateixa llargada
    llarg = max(len(freq_sense), len(freq_amb))
    freq_sense = freq_sense + [0] * (llarg - len(freq_sense))
    freq_amb = freq_amb + [0] * (llarg - len(freq_amb))

    diferencia = []
    for i in range(llarg):
        diferencia.append(freq_amb[i] - freq_sense[i])

    plt.figure(figsize=(8, 5))
    plot_degree_dist('Diferència in-degree (amb operons - sense operons)', diferencia, False)

    k_max = int(np.argmax(diferencia))
    k_min = int(np.argmin(diferencia))
    print('\nPic positiu: grau', k_max, 'amb diferència', diferencia[k_max])
    print('Pic negatiu: grau', k_min, 'amb diferència', diferencia[k_min])

    # ---------- APARTAT C ----------
    _, top_in = degree_distribution(G1, 'in', 'all', 10)
    _, top_out = degree_distribution(G1, 'out', 'all', 10)

    # Diccionari ràpid locus_tag -> producte des del GenBank
    genoma = SeqIO.read("U00096.3.gb", "genbank")
    productes = {}
    for feat in genoma.features:
        if feat.type == "CDS" and "locus_tag" in feat.qualifiers:
            lt = feat.qualifiers["locus_tag"][0]
            productes[lt] = feat.qualifiers.get("product", ["Desconegut"])[0]

    print('\nTop 10 IN-DEGREE (sense operons)')
    print(f"{'Locus tag':<10} {'Nom':<10} {'Tipus':<6} {'In-deg':<8} {'Out-deg':<8} {'Producte (GenBank)'}")
    for locus, in_deg in top_in.items():
        nom = G1.nodes[locus].get('name', 'N/A')
        tipus = G1.nodes[locus].get('ntype', 'N/A')
        out_deg = G1.out_degree(locus)
        prod = productes.get(locus, 'N/A')
        print(f"{locus:<10} {nom:<10} {tipus:<6} {in_deg:<8} {out_deg:<8} {prod}")

    print('\nTop 10 OUT-DEGREE (sense operons)')
    print(f"{'Locus tag':<10} {'Nom':<10} {'Tipus':<6} {'Out-deg':<8} {'In-deg':<8} {'Producte (GenBank)'}")
    for locus, out_deg in top_out.items():
        nom = G1.nodes[locus].get('name', 'N/A')
        tipus = G1.nodes[locus].get('ntype', 'N/A')
        in_deg = G1.in_degree(locus)
        prod = productes.get(locus, 'N/A')
        print(f"{locus:<10} {nom:<10} {tipus:<6} {out_deg:<8} {in_deg:<8} {prod}")

    # ---------- APARTAT D ----------
    from AGICI_lab_S2 import TF_RISet_parse

    genoma = SeqIO.read("U00096.3.gb", "genbank")
    distancies = [0, 25, 50, 100, 200, 500, 1000]

    ordres = []
    mides = []
    lccs = []

    print('Dist  Nodes  Arestes  LCC  Grau mitjà (in/out)')
    for d in distancies:
        Gd = TF_RISet_parse('TF-RISet.tsv', 'TFSet.tsv', True, d, genoma)
        o = Gd.number_of_nodes()
        m = Gd.number_of_edges()
        l = largest_CC_graph(Gd).number_of_nodes()
        ordres.append(o)
        mides.append(m)
        lccs.append(l)
        print(d, o, m, l, round(m / o, 3))

    plt.figure(figsize=(9, 5))
    plt.plot(distancies, ordres, marker='o', label='Nodes')
    plt.plot(distancies, mides, marker='s', label='Arestes')
    plt.plot(distancies, lccs, marker='^', label='Nodes LCC')
    plt.axvline(x=100, color='red', linestyle='--', label='100 pb')
    plt.title('Xarxa segons max_intergenic_dist')
    plt.xlabel('Distància intergènica màxima (pb)')
    plt.ylabel('Recompte')
    plt.legend()
    plt.grid(True)
    plt.show()

    # ---------- APARTAT E ----------

    print("--- %s seconds ---" % (time.time() - start_time)) 
# ------------------- END OF MAIN ------------------------ #