import sys
import networkx as nx
import numpy as np
import time

from typing import List, Tuple
from io import StringIO


def find_ffl(G: nx.DiGraph) -> List[Tuple[str, str, str]]:
    """
    Detect feed-forward loops (X -> Y, X -> Z, Y -> Z).

    Parameters
    ----------
    - param: G : Networkx digraph
        Graph to analyze
    - return: list
        List of FFL motifs, each represented as a tuple (X, Y, Z).
    """
    motifs = []
    successors = {node: set(G.successors(node)) for node in G}

    for x in G:
        for y in successors[x]:
            for z in successors[x] & successors[y]:
                if len({x, y, z}) == 3:
                    motifs.append((x, y, z))

    print(len(motifs))
    return motifs


def find_bf(G: nx.DiGraph) -> List[Tuple[str, str, str, str]]:
    """
    Detect bi-fans: X and Y both regulate Z and W.

    Parameters
    ----------
    - param: G : Networkx digraph
        Graph to analyze
    - return: list
        List of BF motifs, each represented as a tuple (X, Y, Z, W).
    """
    rank = {node: i for i, node in enumerate(G)}
    shared_targets = {}
    for z in G:
        regulators = [x for x in G.predecessors(z) if x != z and G.out_degree(x) >= 2] #vigila loops
        regulators.sort(key=rank.__getitem__) #Volem que A,B sigui el mateix que B,A
        for i, x in enumerate(regulators):
            for y in regulators[i + 1:]:
                shared_targets.setdefault((x, y), []).append(z) #si encara no existeix la parella, la creem i afegim z

    motifs = []
    for (x, y), targets in shared_targets.items():
        for j, z in enumerate(targets):
            for w in targets[j + 1:]:
                motifs.append((x, y, z, w))

    print(len(motifs))
    return motifs

if __name__ == "__main__":

    # Load GraphML content a networkx graph
    graphml_file_name = ['toy_1.graphml',"toy_2.graphml","toy_3.graphml", "toy_4.graphml", "Ecoli_TRN.graphml", "Ecoli_operon_TRN.graphml"]
    for graf in graphml_file_name:
        G = nx.read_graphml(graf)
        print(graf)
        # Print number of motifs
        print("FFL")
        inici = time.time()
        motifs_ffl = find_ffl(G)
        print(time.time()-inici)
        print("BF")
        inici = time.time()
        motifs_bf = find_bf(G)
        print(time.time()-inici)
        print("\n")

