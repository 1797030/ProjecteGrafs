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


def find_ffl_edges(G: nx.DiGraph) -> List[Tuple[str, str, str]]:
    """
    Detect feed-forward loops (X -> Y, X -> Z, Y -> Z) without using
    G.successors: the adjacency sets are built from the edge list.

    Parameters
    ----------
    - param: G : Networkx digraph
        Graph to analyze
    - return: list
        List of FFL motifs, each represented as a tuple (X, Y, Z).
    """
    motifs = []
    # Conjunt de fills de cada node, sense self-loops: així x, y i z ja
    # surten sempre diferents i no cal comprovar-ho dins del bucle
    succ = {}
    for u, v in G.edges():
        if u != v:
            if u in succ:
                succ[u].add(v)
            else:
                succ[u] = {v}

    for x, sx in succ.items():
        for y in sx:
            sy = succ.get(y)
            if sy:
                for z in sx & sy:  # z és fill de x i de y
                    motifs.append((x, y, z))

    print(len(motifs))
    return motifs


def find_bf_edges(G: nx.DiGraph) -> List[Tuple[str, str, str, str]]:
    """
    Detect bi-fans (X and Y both regulate Z and W) without using
    G.predecessors: the regulators of each node are built from the edge list.

    Parameters
    ----------
    - param: G : Networkx digraph
        Graph to analyze
    - return: list
        List of BF motifs, each represented as a tuple (X, Y, Z, W).
    """
    motifs = []
    rank = {node: i for i, node in enumerate(G)}

    # Reguladors de cada node i grau de sortida, sense self-loops
    pred = {}
    out_deg = {}
    for u, v in G.edges():
        if u != v:
            if v in pred:
                pred[v].append(u)
            else:
                pred[v] = [u]
            out_deg[u] = out_deg.get(u, 0) + 1

    # Per a cada parella de reguladors (x, y), la llista d'objectius comuns.
    # Un regulador amb menys de 2 fills no pot formar cap bi-fan
    shared_targets = {}
    for z, regs in pred.items():
        regs = [x for x in regs if out_deg[x] >= 2]
        if len(regs) < 2:
            continue
        regs.sort(key=rank.__getitem__)  # (x, y) i (y, x) són la mateixa parella
        for i, x in enumerate(regs):
            for y in regs[i + 1:]:
                key = (x, y)
                if key in shared_targets:
                    shared_targets[key].append(z)
                else:
                    shared_targets[key] = [z]

    for (x, y), targets in shared_targets.items():
        for j, z in enumerate(targets):
            for w in targets[j + 1:]:
                motifs.append((x, y, z, w))

    print(len(motifs))
    return motifs


def matriu_adjacencia(G: nx.DiGraph) -> Tuple[List[str], np.ndarray]:
    """
    Build the boolean adjacency matrix of G: A[i, j] is True if there is
    an edge from nodes[i] to nodes[j]. Self-loops are removed (diagonal
    set to False) so that the nodes of a motif are always different.

    Parameters
    ----------
    - param: G : Networkx digraph
        Graph to analyze
    - return: tuple
        (nodes, A): list of nodes in G order and the adjacency matrix.
    """
    nodes = list(G)
    A = nx.to_numpy_array(G, nodelist=nodes) != 0
    np.fill_diagonal(A, False)
    return nodes, A


def find_ffl_matriu(G: nx.DiGraph) -> List[Tuple[str, str, str]]:
    """
    Detect feed-forward loops (X -> Y, X -> Z, Y -> Z) using the adjacency
    matrix, without G.successors, G.predecessors or G.edges.

    Parameters
    ----------
    - param: G : Networkx digraph
        Graph to analyze
    - return: list
        List of FFL motifs, each represented as a tuple (X, Y, Z).
    """
    nodes, A = matriu_adjacencia(G)
    motifs = []

    # Només els nodes amb algun fill (fila no buida) poden fer de X
    for x in np.flatnonzero(A.any(axis=1)):
        ys = np.flatnonzero(A[x])  # fills de x: candidats a Y
        # M[i, z] és True si ys[i] -> z i també x -> z
        M = A[ys] & A[x]
        files, zs = np.nonzero(M)
        for y, z in zip(ys[files], zs):
            motifs.append((nodes[x], nodes[y], nodes[z]))

    print(len(motifs))
    return motifs


def find_bf_matriu(G: nx.DiGraph) -> List[Tuple[str, str, str, str]]:
    """
    Detect bi-fans (X and Y both regulate Z and W) using the adjacency
    matrix, without G.successors, G.predecessors or G.edges.

    Parameters
    ----------
    - param: G : Networkx digraph
        Graph to analyze
    - return: list
        List of BF motifs, each represented as a tuple (X, Y, Z, W).
    """
    nodes, A = matriu_adjacencia(G)
    motifs = []

    # Un regulador amb menys de 2 fills no pot formar cap bi-fan
    reg = np.flatnonzero(A.sum(axis=1) >= 2)
    R = A[reg].astype(np.float32)

    # C[i, j] = nombre d'objectius comuns de reg[i] i reg[j]
    C = R @ R.T
    # Parelles i < j (així (x, y) i (y, x) no es repeteixen) amb >= 2 objectius comuns
    parells_i, parells_j = np.nonzero(np.triu(C >= 2, k=1))

    for i, j in zip(parells_i, parells_j):
        x, y = nodes[reg[i]], nodes[reg[j]]
        objectius = [nodes[k] for k in np.flatnonzero(A[reg[i]] & A[reg[j]])]
        for a, z in enumerate(objectius):
            for w in objectius[a + 1:]:
                motifs.append((x, y, z, w))

    print(len(motifs))
    return motifs


# ------------------- TRIA DE VERSIÓ ------------------- #
# "matriu":   versions amb matriu d'adjacència, sense successors/predecessors ni edges (find_ffl_matriu, find_bf_matriu)
# "edges":    versions sense successors/predecessors (find_ffl_edges, find_bf_edges)
# "original": versions amb successors/predecessors (find_ffl, find_bf)
VERSIO = "matriu"

if VERSIO == "matriu":
    find_ffl_triada, find_bf_triada = find_ffl_matriu, find_bf_matriu
elif VERSIO == "edges":
    find_ffl_triada, find_bf_triada = find_ffl_edges, find_bf_edges
elif VERSIO == "original":
    find_ffl_triada, find_bf_triada = find_ffl, find_bf
else:
    raise ValueError(f"VERSIO ha de ser 'matriu', 'edges' o 'original', no {VERSIO!r}")


if __name__ == "__main__":

    # Load GraphML content a networkx graph
    graphml_file_name = ['toy_1.graphml',"toy_2.graphml","toy_3.graphml", "toy_4.graphml", "Ecoli_TRN.graphml", "Ecoli_operon_TRN.graphml"]
    for graf in graphml_file_name:
        G = nx.read_graphml(graf)
        print(graf)
        # Print number of motifs
        print("FFL")
        inici = time.time()
        motifs_ffl = find_ffl_triada(G)
        print(time.time()-inici)
        print("BF")
        inici = time.time()
        motifs_bf = find_bf_triada(G)
        print(time.time()-inici)
        print("\n")

