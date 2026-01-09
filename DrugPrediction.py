import random
import numpy as np
import pandas as pd
import numpy.ma as ma
import networkx as nx

import argparse

parser = argparse.ArgumentParser(description="scGPSnet Drug Prediction")
parser.add_argument(
    "--diseaseModulePath",
    type=str,
    required=True,
    help="Path to the Disease Module",
)
args = parser.parse_args()
DiseaseModulePath = args.diseaseModulePath


def read_set_from_file(filename):
    my_set = set()
    with open(filename, "r") as file:
        for line in file:
            item = line.strip()
            my_set.add(item)
    return my_set


Final_Module_SYMBOL = read_set_from_file(DiseaseModulePath)

HGNC_ref = pd.read_csv("./HGNC.csv")

HGNC_ref = HGNC_ref.dropna(subset=["entrez_id"])

HGNC_ref["entrez_id"] = HGNC_ref["entrez_id"].astype(int)

Final_Module_ENTREZ = set(
    HGNC_ref[HGNC_ref["symbol"].isin(Final_Module_SYMBOL)]["entrez_id"]
)


def save_set_to_file(filename, my_set):
    with open(filename, "w") as file:
        for item in my_set:
            file.write(str(item) + "\n")


save_set_to_file("./output/DiseaseModuleENTREZ.txt", Final_Module_ENTREZ)


class DrugTarget(object):
    def __init__(self, dt="./DrugTargetNetwork.txt"):
        self.d2t = {}
        with open(dt) as fi:
            for line in fi:
                d, t = line.strip("\n").split("\t")
                self.d2t.setdefault(d, []).append(t)
        self.drugs = sorted(self.d2t)

    def Screen(self, genes, repeat):
        interactome = Interactome(binSize=100)
        genes = interactome.Name2Index(genes)
        with open(Drug_File, "w") as f:
            for drug in self.drugs:
                targets = interactome.Name2Index(self.d2t[drug])
                if targets:
                    d, z, p = interactome.ProximityZ(targets, genes, repeat=repeat)
                    txt = "%s D: %.3f  Z: %s%.3f  P: %.3f\n" % (
                        drug,
                        d,
                        "" if z < 0 else " ",
                        z,
                        p,
                    )
                    f.write(txt)


class Interactome(object):
    def __init__(
        self,
        pathG="./HumanInteractome.tsv",
        pathSD="./HumanInteractome.npy",
        binSize=300,
    ):
        self.G = nx.read_edgelist(
            pathG, delimiter="\t", data=[("src", str), ("typ", str)]
        )
        self.G.remove_edges_from(nx.selfloop_edges(self.G))
        self.SD = np.load(pathSD, allow_pickle=True)
        self.nodes = sorted(self.G.nodes())
        self.i2n = {index: node for index, node in enumerate(self.nodes)}
        self.n2i = {node: index for index, node in enumerate(self.nodes)}
        self.i2d = {}
        self.d2i = {}
        for node, degree in self.G.degree():
            index = self.n2i[node]
            if degree in self.d2i:
                self.d2i[degree].append(index)
            else:
                self.d2i[degree] = [index]
            self.i2d[index] = degree
        self.dmin = min(self.d2i.keys())
        self.dmax = max(self.d2i.keys())
        self.binSize = binSize
        self.d2b = {}
        self.b2i = {0: []}
        degrees = sorted(self.d2i.keys())
        b = 0
        for curr, till in zip(degrees, degrees[1:] + [degrees[-1] + 1]):
            for d in range(curr, till):
                self.d2b[d] = b
            self.b2i[b].extend(self.d2i[curr])
            if curr != degrees[-1] and len(self.b2i[b]) >= binSize:
                b += 1
                self.b2i[b] = []
        if len(self.b2i[b]) < binSize and b > 0:
            for d in range(degrees[-1], -1, -1):
                if self.d2b[d] != b:
                    break
                self.d2b[d] = b - 1
            self.b2i[b - 1].extend(self.b2i[b])
            del self.b2i[b]

    def Name2Index(self, names, skipUnknown=True):
        if skipUnknown:
            return [self.n2i[n] for n in names if n in self.n2i]
        else:
            return [self.n2i[n] for n in names]

    def DegreePreserveSampling(self, indexes):
        b2n = {}
        for index in indexes:
            b = self.d2b[max(self.dmin, min(self.dmax, self.i2d[index]))]
            if b not in b2n:
                b2n[b] = 0
            b2n[b] += 1
        for b in b2n:
            if b2n[b] > len(self.b2i[b]):
                raise ValueError(
                    "Number to sample > size of bin. Try to increase binSize"
                )
        while True:
            yield sum([random.sample(self.b2i[b], b2n[b]) for b in sorted(b2n)], [])

    def Proximity(self, mod1, mod2):
        SD = self.SD[np.ix_(mod1, mod2)]
        closest1 = SD.min(0)
        closest2 = SD.min(1)
        return (closest1.sum() + closest2.sum()) / (closest1.count() + closest2.count())

    def ProximityRandom(self, mod1, mod2, repeat):
        result = np.zeros(repeat)
        index = 0
        for mod1r, mod2r in zip(
            self.DegreePreserveSampling(mod1), self.DegreePreserveSampling(mod2)
        ):
            v = self.Proximity(mod1r, mod2r)
            if not ma.is_masked(v):
                result[index] = v
                index += 1
                if index == repeat:
                    break
        return result

    def ProximityZ(self, mod1, mod2, repeat):
        d = self.Proximity(mod1, mod2)
        b = self.ProximityRandom(mod1, mod2, repeat=repeat)
        z, p = Z_Score(d, b)
        return d, z, p


def Z_Score(real, background):
    m = background.mean()
    s = background.std(ddof=1)
    z = (real - m) / s
    p = np.mean(background < real)
    return z, p


Drug_File = "./output/DrugRepurposing.txt"
input1 = "DRUG"
input2 = "./output/DiseaseModuleENTREZ.txt"
repeat = int(1000)
random.seed(int(0))

if input1 == "DRUG":
    with open(input2) as fi:
        genes = fi.read().splitlines()
    dt = DrugTarget()
    dt.Screen(genes, repeat=repeat)
else:
    with open(input1) as fi:
        genes1 = fi.read().splitlines()
    with open(input2) as fi:
        genes2 = fi.read().splitlines()
    interactome = Interactome()
    genes1 = interactome.Name2Index(genes1)
    genes2 = interactome.Name2Index(genes2)
    d, z, p = interactome.ProximityZ(genes1, genes2, repeat=repeat)
    print("D: %.3f  Z: %s%.3f  P: %.3f" % (d, "" if z < 0 else " ", z, p))
