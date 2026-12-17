#!/usr/bin/env python
# -*- coding: utf-8 -*-
import os, sys
import itertools
import json
import re
import copy
import argparse
import networkx as nx
import fileinput
from operator import methodcaller
from operator import itemgetter
#from networkx import Graph
#from networkx import readwrite
#from Bio import bgzf
import json
from collections import deque
from collections import OrderedDict
from io import StringIO
import io
from subprocess import Popen, PIPE, STDOUT
import time
import requests
import logging
import math
import urllib
import urllib.parse
import xml.etree.ElementTree as ET
import collections
import concurrent.futures

__version__ = "1.2.3"


def get_panaconda_version():
    pyproject_path = os.path.join(os.path.dirname(os.path.dirname(os.path.realpath(__file__))), "pyproject.toml")
    if os.path.isfile(pyproject_path):
        try:
            with open(pyproject_path, "r", encoding="utf-8") as fh:
                m = re.search(r'^\s*version\s*=\s*["\']([^"\']+)["\']', fh.read(), re.MULTILINE)
                if m:
                    return m.group(1)
        except OSError:
            pass
    try:
        from importlib.metadata import version as _pkg_version
        return _pkg_version("panaconda")
    except Exception:
        return __version__


embed_info = False

##This script expects files which contain a list of consecutive protein family ID's for the replicons in an organism
## and some kind of summary information about where the kmers come from

##Class for storing information about the origin of a Kmer
class featureInfo():
        #expand to parse out this information from different sources
    def __init__(self, line=None):
        self.md5=None
        self.contig_id=None
        self.genome_id=None
        self.feature_id=None
        self.feature_ref=None
        self.group_id=None
        self.group_num=None
        self.start=None
        self.end=None
        self.strand='+'
        self.function=""
        self.rf_forward=None # when this feature leaves out of its kmer window (left side) its in transition to this rf-node
        self.rf_reverse=None # when this feature leaves out of the kmer window (right side) its in transition to this rf-node
        self.pg_assignment=None
        self.repeat_num=1 #the local repeat number for this 'character'
        self.instance_key=None
        self.rf_ends=[]#Stores orieintation information as which rf-nodes this feature enters/exits

    def addRFPointer(self, direction, pointer):
        if direction=="increase":
            self.rf_forward=pointer
        else:
            self.rf_reverse=pointer

    def addEndInfo(self, rf_id, rhs, direction):
        self.rf_ends.append((rf_id, rhs, direction)) # storing the id of the feature on the rhs for convenience. effectively tells you what side *this* feature is on

    def getContextValue(self, context):
        if context=="genome":
            return self.genome_id
        elif context=="contig":
            return self.contig_id
        else:
            return None


##Class for storing all the geneInfo in a particular node
##along with the kmer information. does not store information in direction
##specific way.
class rfNode():
    def __init__(self, nodeID, feature_list, ksize, reverse, palindrome):
        self.features=[set([]),set([])]# first position represents a k-lengthed series of features in the positive direction; the second, in reverse
        self.positive_features=[0]
        self.negative_features=[1]
        self.assigned_features=[set([]),set([])]# first position represents a k-lengthed series of features in the positive direction; the second, in reverse
        self.addFeatures(reverse, feature_list)
        self.duplicate=False #whether this node is duplicated in any context bin
        self.nodeID=nodeID
        self.palindrome=palindrome
        self.split=False
        self.has_forward=False
        self.has_reverse=False
        self.numBins =0
    
    def bidirectional(self):
        return (len(self.features[0]) > 0 or len(self.assigned_features[0]) > 0) and (len(self.features[1]) > 0 or len(self.assigned_features[1]) > 0)

    def anchorNode(self):
        return (not self.duplicate) and (not self.palindrome)
    def numFeatures(self):
        return len(self.features[0])+len(self.features[1])

    def addFeatures(self, reverse, feature_list):
        if(reverse):
            self.features[-1].add(feature_list[-1])#for space efficency only store right most feature in kmer
            self.has_reverse=True
        else:
            self.features[0].add(feature_list[-1])#for space efficency only store right most feature in kmer
            self.has_forward=True


        
class featureParser():
    def __init__(self, **kwargs):
        self.feature_files=kwargs['feature_files']
        self.feature_selector=kwargs['feature_selector']
        self.file_type=kwargs['file_type']
        self.parse_function=kwargs['parse_function']
        self.alpha=kwargs["alpha"]
        self.parse=None
        self.ip = None
        self.plaintab={'genome':0,'contig':1,'feature':2,'start':3, 'end':4, 'group':5}
        #self.ip={'taxid':2, 'genome':1, 'contig':3,'feature':2,'start':4, 'end':5, 'group':0}
        self.pc_figfam={'genome':0,'contig':2,'feature':5,'start':9, 'end':10, 'strand':11, 'group':15, 'function':14, 'organism':1}
        self.pc_plfam={'genome':0,'contig':2,'feature':5,'start':9, 'end':10, 'strand':11, 'group':16, 'function':14, 'organism':1}
        self.pc_pgfam={'genome':0,'contig':2,'feature':5,'start':9, 'end':10, 'strand':11, 'group':17, 'function':14, 'organism':1}
        if self.file_type=="patric_tab" or self.file_type=="patric_genomes":
            self.parse=self.parseFeatureTab
            self.ip = self.plaintab
            if self.alpha=="figfam_id":
                self.ip = self.pc_figfam
            if self.alpha=="plfam_id":
                self.ip = self.pc_plfam
            if self.alpha=="pgfam_id":
                self.ip = self.pc_pgfam
    

    def parseFeatureTab(self):
        #if parsing the feature_files to download patric genome ids, need to use the generator defined by genome_id_feature_gen
        if self.file_type=="patric_genomes":
            generator = self.genome_id_feature_gen()
        else:
            generator = fileinput.input(files=self.feature_files)
        #if files is empty it should read from stdin
#         for line in fileinput.input(files=self.feature_files):
        for line in generator:
            result=featureInfo()
            header=False
            try:
                header = line.startswith('#')
                if header:
                    #define column position based on header
                    parts=line.strip().replace("#","").split("\t")
                    valid_cols = {'genome', 'contig', 'feature', 'start', 'end', 'strand', 'group', 'function', 'organism'}
                    new_ip = {}
                    x=0
                    while x < len(parts):
                        cur_part=parts[x].lower()
                        if cur_part in valid_cols or cur_part in self.ip:
                            new_ip[cur_part]=x
                        x+=1
                    self.ip = new_ip
                    continue

                else:
                    parts =[p.replace('"', '') for p in line.strip().split("\t")]
                    result.group_id=parts[self.ip['group']]
                    result.contig_id=parts[self.ip['contig']]
                    result.genome_id=parts[self.ip['genome']]
                    result.start=int(parts[self.ip['start']])
                    result.end=int(parts[self.ip['end']])
                    if 'strand' in self.ip and self.ip['strand'] < len(parts):
                        result.strand = parts[self.ip['strand']]
                    result.feature_ref = parts[self.ip['feature']]
                    if 'organism' in self.ip and self.ip['organism'] < len(parts):
                        result.organism = parts[self.ip['organism']]
                    
                    if self.file_type=="patric_genomes" or self.alpha=="pgfam_id":
                        result.md5 = parts[-1]
                    
                    if self.parse_function and 'function' in self.ip and self.ip['function'] < len(parts):
                        result.function = parts[self.ip['function']]
            except:
                logging.debug("warning: couldn't parse line: "+line)
                continue
            yield result

    def chunker(self, seq, size):
        return (seq[pos:pos + size] for pos in range(0, len(seq), size))

    def genome_id_feature_gen(self, limit=25000):
        genome_ids = []
        seen_gids = set()

        # Will open all files, or stdin if no arguments passed
        for line in fileinput.input(files=self.feature_files):
            delim = r'; |, |,|;| |\t'
            parsed = re.split(delim, line.strip())

            for l in parsed:
                # Strip single quotes AND double quotes
                clean_id = l.strip().replace('"', '').replace("'", "")
                if clean_id and clean_id != "genome_id" and clean_id not in seen_gids:
                    seen_gids.add(clean_id)
                    genome_ids.append(clean_id)

        logging.info("genome_ids: " + ",".join(genome_ids))

        # BV-BRC p3-api enforces a hard server-side maximum of 25,000 rows per HTTP request.
        # Paginate each chunk with limit(page_size,offset) and a unique sort tie-breaker (+patric_id)
        # so multi-genome batches never silently truncate at 25,000 features.
        page_size = min(int(limit), 25000) if limit and int(limit) > 0 else 25000
        base = "https://www.bv-brc.org/api/genome_feature/"
        select = (
            "select(genome_id,genome_name,accession,annotation,feature_type,patric_id,"
            "refseq_locus_tag,alt_locus_tag,uniprotkb_accession,start,end,strand,na_length,"
            "gene,product,figfam_id,plfam_id,pgfam_id,go,ec,pathway,aa_sequence_md5)"
            "&sort(+genome_id,+accession,+start,+patric_id)"
        )
        headers = {
            "accept": "text/tsv",
            "content-type": "application/rqlquery+x-www-form-urlencoded"
        }

        for gids in self.chunker(genome_ids, 5):
            gids_str = ",".join(gids)
            selectors = [
                "ne(feature_type,source)",
                "eq(annotation,PATRIC)",
                f"in({self.feature_selector},({gids_str}))"
            ]
            genomes = f"and({','.join(selectors)})"

            offset = 0
            while True:
                limit_str = f"limit({page_size},{offset})"
                query = "&".join([genomes, limit_str, select])
                # URL-encode the query so '+' sort prefixes become '%2B' while keeping RQL delimiters intact
                encoded_query = urllib.parse.quote(query, safe='&()=,')

                r = None
                for attempt in range(3):
                    try:
                        r = requests.post(url=base, data=encoded_query, headers=headers, stream=True, timeout=120)
                        if r.ok:
                            break
                        logging.warning(
                            f"Error in BV-BRC API request (attempt {attempt + 1}/3, offset={offset}): "
                            f"{r.status_code} {r.reason}"
                        )
                    except requests.RequestException as exc:
                        logging.warning(
                            f"BV-BRC API request exception (attempt {attempt + 1}/3, offset={offset}): {exc}"
                        )
                    if attempt < 2:
                        time.sleep(1.5 * (attempt + 1))

                if r is None or not r.ok:
                    status_msg = f"{r.status_code} {r.reason}" if r is not None else "no response"
                    raise RuntimeError(
                        f"Failed to fetch genome features from BV-BRC API for [{gids_str}] at offset {offset}: {status_msg}"
                    )

                if r.encoding is None:
                    r.encoding = "utf-8"

                content_range = r.headers.get("Content-Range", "")
                total_available = None
                if "/" in content_range:
                    try:
                        total_available = int(content_range.rsplit("/", 1)[1].strip())
                    except ValueError:
                        total_available = None

                data_rows = 0
                for line_idx, line in enumerate(r.iter_lines(decode_unicode=True)):
                    if not line:
                        continue
                    stripped = line.lstrip('"')
                    if line_idx == 0 and stripped.startswith("genome_id"):
                        continue
                    data_rows += 1
                    yield line

                if data_rows == 0:
                    break
                offset += data_rows
                if total_available is not None and offset >= total_available:
                    break
                if data_rows < page_size:
                    break

##CALCULATE DIVERSITY QUOTIENT!!! GENUS/TOTAL GENOMES
##CALCULATE NORMALIZED NUMBER WEIGHT of NUMBER OF genomes in edge/ total number of genomes

##This class is for storing dictionary structures that facilitate different pan-genome graph calculations
##Parameters are filepaths and the size of kmer to use
#GraphMaker(feature_tab=some_file, context="genome")
class GraphMaker():
    def __init__(self, **kwargs):#feature_file, family_file, summary_file, ksize, ignore_fams=set([])):
        self.feature_parser=None
        label_func = kwargs.get("label_function", False)
        alpha = kwargs.get("alpha", "pgfam_id")
        #convert option passed to file_type
        self.feature_parser=featureParser(feature_files=kwargs["feature_files"], feature_selector=kwargs.get("feature_selector", "genome_id"), file_type=kwargs.get("file_type", "patric_tab"), parse_function=label_func, alpha=alpha)
        self.context=kwargs.get("context", "genome") #should be ["genome", "contig", "feature"]
        self.context_levels={"genome":0,"contig":1,"feature":2}
        self.ksize=kwargs.get("ksize", 3)
        self.break_conflict=kwargs.get("break_conflict", False)
        self.label_function=label_func
        self.diversity=kwargs.get("diversity", "genus")
        self.all_diversity={}#for tracking total taxa numbers in the graph
        self.num_pg_nodes=0
        self.rf_graph=nx.DiGraph()# the rf-graph (close to de bruijn) created from series of features with group designations
        self.pg_graph=pFamGraph()# pg-graph is an undirected grpah
        self.rf_node_index=[]
        self.replicon_map=OrderedDict()#stores {genome_id:OrderedDict(contig_id)}
        self.minSeq = kwargs.get("minSeq", 1)
        self.no_edge=set([])
        self.conflicts={}
        self.contig_order={}#stores {genome_id:OrderedDict{contig_id:[feature_number]}}
        self.contig_unorder={}#stores {genome_id:OrderedDict{contig_id:[feature_number]}}
        self.order_contigs=False
        self.contig_to_rf ={}# track which contigs have which rf-nodes
        self.contig_weight={} # for calculating which contigs should be prioritized in traversal to use in layout algorithm
        self.traverse_priority = None
        self.groups_seen={}
        self.group_index=[]
        self.context_bin=set([])
        self.feature_index=[]
        self.debug = False
        self.prebundle = False
        self.eat_repeats =False
        self.anchor_instance_keys={} #structured as {instance_key: [pg_assignment, [features with this instance key]]}
        self.non_anchor_guides={} # this is a lookup with the following structure [pg_id][rf_id]=feature_id. Allows looking of a guide_feature based on the pan-genome/transition to a particular rf_id. Should get limited use.
        #self.ignore_fams=ignore_fams
        self.kmerLevel=0 #the level of a kmer increases if it occurs in repeated series with itself
        self.kmerLookup={}#stores array for contig info and set for pointing to the next kmer 
        self.cur_rf_node=None
        self.prev_node=None
        self.pg_node_alt={}#for a given visit to an rf-node, for a given kmer position if there are multiple pg-nodes x=set([p1, p2, p3]) store it as pg_node_alt[pg1]=x, pg_node_alt[pg2]=x, etc.
        self.prev_indices=[]
        self.rf_starting_list=[]
        self.visit_number=0
        self.alt_counter =0
        self.similarity_matrix = collections.defaultdict(lambda: collections.defaultdict(int))
        self.contig_polarity = {}
        #based on the feature that is leaving the kmer: flip 0/1, orientation forward/reverse 0/1, leaving_position left/right 0/f1
        #gives position of the newest feature in the next kmer, the adjustment to the leaving feature to get the rhs of next kmer
        self.projection_table=[[[
            {"nxt_position":1,"rhs_adj":self.ksize,"feature_adj":self.ksize},# ++ lp=0
            {"nxt_position":0,"rhs_adj":-1,"feature_adj":-self.ksize} # ++ lp=k-1
            ],[
            {"nxt_position":1,"rhs_adj":-self.ksize,"feature_adj":-self.ksize},#projection_table[0][0][0] -- lp=0
            {"nxt_position":0,"rhs_adj":1,"feature_adj":self.ksize} #projection_table[0][0][1] -- lp=k-1
            ]],[[
            {"nxt_position":0,"rhs_adj":1,"feature_adj":self.ksize},# +- lp=0
            {"nxt_position":1,"rhs_adj":-self.ksize,"feature_adj":-self.ksize} # +- lp=k-1
            ],[
            {"nxt_position":0,"rhs_adj":-1,"feature_adj":-self.ksize},# -+ lp=0
            {"nxt_position":1,"rhs_adj":self.ksize,"feature_adj":self.ksize} # -+ lp=k-1
            ]]]

        #based on target info: orientation 0/1 forward/reverse, kmer_side 0/1 left/right 
        self.rhs_adj_table=[[
            {"new_feature_adj":-(self.ksize-1),"prev_feature_adj":-(self.ksize-2),"leaving_feature_adj":0},# increasing left side
            {"new_feature_adj":0,"prev_feature_adj":-1,"leaving_feature_adj":-(self.ksize-1)} # increasing right side
            ],[
            {"new_feature_adj":(self.ksize-1),"prev_feature_adj":(self.ksize-2),"leaving_feature_adj":0},#decreasing left side
            {"new_feature_adj":0,"prev_feature_adj":1,"leaving_feature_adj":self.ksize-1}#decreasing right side
            ]]

        #self.pg_initial=[] #initial node storage
        #self.pg_ptrs=[] #idx of nodes. for merging identity
        #self.figfamHash={}#stores sets of coordinates for each figfam used to distinguish between paralogs/orthologs/distant orthologs
        #self.summaryLookup={}
        #self.familyInfo={}
        #self.locationHash={}#stores the disambiguated 'version' of the protein family. hashed by (seq. accession, location)
        #self.geneHash={} #storing information about the individual genes
        #self.replicon_edges_dict={}#stores which replicons have which edges
        #self.summary_level=None#taxon level at which to summarize
        #self.ksize=ksize #size of the kmer to store
        #self.recentK=deque(maxlen=ksize-1)#used for elevating k-mers to the next level
        #self.replicon_map={}#stores relationships between org_ids and contig_ids (contig_ids)
        #self.parseFeatures(feature_file)
        #h=hpy()
        #print h.heap()	
        #self.parseSummary(summary_file)
        #self.parseFamilyInfo(family_file)



    def checkRFGraph(self):
        ambig=0
        for r in self.rf_node_index:
            if r.numFeatures() > 0:
                ambig+=1
        logging.info("rf-graph: "+str(ambig)+" nodes unexapanded")
                #assert LogicError("RFNode unexpanded")
    def checkPGGraph(self):
        for cnode in self.pg_graph.nodes(data=True):
            if len(cnode[1]["features"]) == 0 :
                logging.warning("pg-graph node "+str(cnode[0])+"has no features")
            group_id=None
            for g in cnode[1]["features"]:
                
                if g in ["md5", "start", "end", "info"]:
                    continue
                
                for contig in cnode[1]["features"][g]:
                    for f in cnode[1]["features"][g][contig]:
                        if group_id == None:
                            group_id = self.feature_index[int(f)].group_id
                        elif group_id != self.feature_index[int(f)].group_id:
                            raise Exception("LogicError")

    def calcStatistics(self):
        stats=[]
        stats.append("rf-graph:")
        stats.append("nodes "+str(self.rf_graph.number_of_nodes()))
        stats.append("edges "+str(self.rf_graph.number_of_edges()))
        stats.append("ps-graph:")
        stats.append("nodes "+str(self.pg_graph.number_of_nodes()))
        stats.append("edges "+str(self.pg_graph.number_of_edges()))
        stats.append("alt-nodes "+str(self.alt_counter))
        logging.warning("\n"+"\n".join(stats))

    def write_contigs(self, contig_file, unsorted_file=None):
            
        #first assure that all contigs are represented
        missing_contigs=0
        missing_genomes=0
        for k,v in self.replicon_map.items():
            if k not in self.contig_order:
                missing_genomes+=1
                logging.warning("WARNING: missing genome in contig order "+k+"\n")
                self.contig_order.setdefault(k, OrderedDict())
            for contig_id in v.keys():
                if contig_id not in self.contig_order[k]:
                    missing_contigs+=1
                    logging.warning("WARNING: missing contig in contig order "+" ".join([k,contig_id])+"\n")
                    if unsorted_file != None:
                        self.contig_unorder.setdefault(k,{}).setdefault(contig_id,[])
                    else:
                        self.contig_order[k].setdefault(contig_id,[])
        if missing_contigs or missing_genomes:
            logging.warning("WARNING: missing genomes count "+str(missing_genomes)+" missing contigs count "+str(missing_contigs)+"\n")
        with open(contig_file, 'w') as ch:
            for g in self.replicon_map.keys():
                ch.write("\t".join([g] + list(self.contig_order[g].keys())) + "\n")
        if unsorted_file != None:
            with open(unsorted_file, 'w') as ch:
                for g in self.contig_unorder.keys():
                    ch.write("\t".join([g] + list(self.contig_unorder[g].keys())) + "\n")

    def compute_synteny_tree(self):
        """
        Compute a midpoint-rooted Neighbor-Joining (NJ) pan-synteny tree (Newick string)
        from pairwise shared syntenic adjacencies and pan-synteny nodes across genomes.
        """
        if hasattr(self, "synteny_tree_newick") and self.synteny_tree_newick:
            return self.synteny_tree_newick

        genomes = sorted(self.replicon_map.keys())
        n_gen = len(genomes)
        if n_gen == 0:
            self.synteny_tree_newick = ";"
            return self.synteny_tree_newick
        if n_gen == 1:
            self.synteny_tree_newick = f"({genomes[0]}:0.01);"
            return self.synteny_tree_newick
        if n_gen == 2:
            self.synteny_tree_newick = f"({genomes[0]}:0.01,{genomes[1]}:0.01);"
            return self.synteny_tree_newick

        # Collect per-genome pan-synteny node sets and undirected syntenic adjacency sets
        genome_nodes = {g: set() for g in genomes}
        genome_edges = {g: set() for g in genomes}

        for u, d in self.pg_graph.nodes(data=True):
            feats = d.get("features", {})
            if isinstance(feats, dict):
                for g in feats.keys():
                    if g in genome_nodes:
                        genome_nodes[g].add(u)

        for u, v, d in self.pg_graph.edges(data=True):
            ekey = (u, v) if str(u) <= str(v) else (v, u)
            egens = d.get("genomes", set())
            if isinstance(egens, str):
                egens = [x for x in egens.split(",") if x]
            for g in egens:
                if g in genome_edges:
                    genome_edges[g].add(ekey)

        # Pairwise synteny Dice distance matrix (70% syntenic adjacency conservation + 30% pan-synteny node sharing)
        dist = {i: {} for i in range(n_gen)}
        for i in range(n_gen):
            dist[i][i] = 0.0
            gi = genomes[i]
            ei = genome_edges[gi]
            ni = genome_nodes[gi]
            for j in range(i + 1, n_gen):
                gj = genomes[j]
                ej = genome_edges[gj]
                nj = genome_nodes[gj]
                denom_e = len(ei) + len(ej)
                d_edge = 1.0 - (2.0 * len(ei & ej) / denom_e) if denom_e > 0 else 1.0
                denom_n = len(ni) + len(nj)
                d_node = 1.0 - (2.0 * len(ni & nj) / denom_n) if denom_n > 0 else 1.0
                d_ij = max(1e-5, 0.7 * d_edge + 0.3 * d_node)
                dist[i][j] = d_ij
                dist[j][i] = d_ij

        # Build unrooted tree graph via Neighbor-Joining (Saitou & Nei 1987)
        adj = {i: {} for i in range(n_gen)}
        tip_labels = {i: genomes[i] for i in range(n_gen)}
        active = list(range(n_gen))
        next_node = n_gen

        while len(active) > 2:
            m = len(active)
            r_sum = {u: sum(dist[u][v] for v in active if v != u) for u in active}
            best_pair = None
            best_q = float("inf")
            for idx_a in range(m):
                u = active[idx_a]
                for idx_b in range(idx_a + 1, m):
                    v = active[idx_b]
                    q = (m - 2) * dist[u][v] - r_sum[u] - r_sum[v]
                    if q < best_q:
                        best_q = q
                        best_pair = (u, v)

            u, v = best_pair
            d_uv = dist[u][v]
            delta = (r_sum[u] - r_sum[v]) / float(m - 2)
            lim_u = max(1e-5, 0.5 * (d_uv + delta))
            lim_v = max(1e-5, 0.5 * (d_uv - delta))

            w = next_node
            next_node += 1
            adj[w] = {u: lim_u, v: lim_v}
            adj[u][w] = lim_u
            adj[v][w] = lim_v

            dist[w] = {w: 0.0}
            for k in active:
                if k in (u, v):
                    continue
                d_wk = max(1e-5, 0.5 * (dist[u][k] + dist[v][k] - d_uv))
                dist[w][k] = d_wk
                dist[k][w] = d_wk

            active.remove(u)
            active.remove(v)
            active.append(w)

        # Join final 2 active nodes
        u, v = active[0], active[1]
        d_uv = max(1e-5, dist[u][v])
        adj[u][v] = d_uv
        adj[v][u] = d_uv

        # Midpoint rooting: find the pair of tips with maximum patristic distance
        def bfs_patristic(start_node):
            visited = {start_node: (0.0, None)}
            stack = [start_node]
            while stack:
                curr = stack.pop()
                cur_d, _ = visited[curr]
                for nb, w_len in adj[curr].items():
                    if nb not in visited:
                        visited[nb] = (cur_d + w_len, curr)
                        stack.append(nb)
            return visited

        max_span = -1.0
        far_pair = (0, 1)
        far_parents = None
        for t1 in range(n_gen):
            vis = bfs_patristic(t1)
            for t2 in range(t1 + 1, n_gen):
                d_12 = vis[t2][0]
                if d_12 > max_span:
                    max_span = d_12
                    far_pair = (t1, t2)
                    far_parents = vis

        # Reconstruct path from far_pair[1] back to far_pair[0]
        path = []
        curr = far_pair[1]
        while curr is not None:
            path.append(curr)
            curr = far_parents[curr][1]
        path.reverse()

        half_span = max_span / 2.0
        accum = 0.0
        root_edge = (path[0], path[1])
        dist_from_a = adj[path[0]][path[1]] / 2.0
        for idx_p in range(len(path) - 1):
            a_n, b_n = path[idx_p], path[idx_p + 1]
            e_len = adj[a_n][b_n]
            if accum + e_len >= half_span:
                root_edge = (a_n, b_n)
                dist_from_a = half_span - accum
                break
            accum += e_len

        a_n, b_n = root_edge
        total_ab = adj[a_n][b_n]
        len_a = max(1e-5, dist_from_a)
        len_b = max(1e-5, total_ab - dist_from_a)

        def format_label(lbl):
            s = str(lbl)
            if any(ch in s for ch in " (),:;[]'\""):
                return "'" + s.replace("'", "_") + "'"
            return s

        def build_subtree(node, parent):
            children = [nb for nb in adj[node].keys() if nb != parent]
            if not children:
                return format_label(tip_labels.get(node, node))
            sub_strs = []
            for ch in children:
                ch_len = max(1e-5, adj[node][ch])
                sub_strs.append(f"{build_subtree(ch, node)}:{ch_len:.5f}")
            return "(" + ",".join(sub_strs) + ")"

        left_nwk = build_subtree(a_n, b_n)
        right_nwk = build_subtree(b_n, a_n)
        self.synteny_tree_newick = f"({left_nwk}:{len_a:.5f},{right_nwk}:{len_b:.5f});"
        return self.synteny_tree_newick

    def write_reports(self, base_path):
        import csv
        
        # Strip extension to use as a prefix
        prefix = base_path.replace(".gexf", "").replace(".gfa", "")
        
        logging.warning("Exporting tabular TSV, AGP, and Mauve contig ordering reports...")

        if not hasattr(self, "inline_scaffold_joins"):
            self.detect_inline_scaffolds()

        # 0. Pan-Synteny Neighbor-Joining Tree (.nwk)
        synteny_nwk = self.compute_synteny_tree()
        if synteny_nwk:
            with open(f"{prefix}_synteny_tree.nwk", 'w') as f:
                f.write(synteny_nwk + "\n")

        # 1. Synteny Similarity Matrix
        with open(f"{prefix}_synteny_similarity.tsv", 'w') as f:
            writer = csv.writer(f, delimiter='\t')
            keys = sorted(self.similarity_matrix.keys())
            writer.writerow(["ID"] + keys)
            for k1 in keys:
                row = [k1] + [self.similarity_matrix[k1].get(k2, 0) for k2 in keys]
                writer.writerow(row)
                
        # 2. Scaffolding Recommendations (Detailed Contig-End & Contiguous Anchor Packet Report)
        with open(f"{prefix}_scaffold_recommendations.tsv", 'w') as f:
            writer = csv.writer(f, delimiter='\t')
            writer.writerow([
                "Scaffold_Event_ID",
                "Status",
                "Target_Genome",
                "Contig_1",
                "Contig_1_Orient",
                "Contig_1_End",
                "Contig_1_Tip_Overhang",
                "Contig_2",
                "Contig_2_Orient",
                "Contig_2_End",
                "Contig_2_Tip_Overhang",
                "Join_Type",
                "Gap_Or_Overlap_Nodes",
                "Node_U_ID",
                "Node_U_Family",
                "Node_W_ID",
                "Node_W_Family",
                "Upstream_Anchor_Packet_Len",
                "Downstream_Anchor_Packet_Len",
                "Upstream_Anchor_Families",
                "Downstream_Anchor_Families",
                "Bridge_Or_Overlap_Families",
                "Supporting_Ref_Genomes",
                "Consensus_Support_Weight"
            ])
            for jrec in getattr(self, "inline_scaffold_joins", []):
                writer.writerow([
                    jrec["event_id"],
                    jrec["status"],
                    jrec["target_genome"],
                    jrec["contig_1"],
                    jrec["orient_1"],
                    jrec["end_1"],
                    jrec["tip_1"],
                    jrec["contig_2"],
                    jrec["orient_2"],
                    jrec["end_2"],
                    jrec["tip_2"],
                    jrec["join_type"],
                    jrec["gap_nodes_count"],
                    jrec["u_node"],
                    jrec["u_family"],
                    jrec["w_node"],
                    jrec["w_family"],
                    jrec["up_packet_len"],
                    jrec["down_packet_len"],
                    ",".join(jrec["up_packet_families"]),
                    ",".join(jrec["down_packet_families"]),
                    ",".join(jrec["bridge_families"]),
                    ",".join(jrec["ref_genomes"]),
                    f"{jrec['support_weight']:.4f}"
                ])

        # 2b. NCBI AGP v2.1 Standard Scaffold File (.agp)
        with open(f"{prefix}_scaffolds.agp", 'w') as f:
            f.write("##agp-version\t2.1\n")
            f.write("# Generated by Panaconda Contiguous Anchor Packet In-Line Scaffolding\n")
            f.write("# object\tobject_beg\tobject_end\tpart_number\tcomponent_type\tcomponent_id_or_gap_len\tcomponent_beg_or_gap_type\tcomponent_end_or_linkage\torientation_or_evidence\n")
            for g_id, sdata in getattr(self, "genome_superscaffolds", {}).items():
                scaf_idx = 1
                for scaf in sdata.get("scaffolds", []):
                    topo = scaf["topology"]
                    chain = scaf["chain"]
                    obj_name = f"{g_id}_scaffold_{scaf_idx}" + ("_circular" if topo == "circular" else "")
                    scaf_idx += 1
                    obj_pos = 1
                    part_num = 1
                    for idx_c, item in enumerate(chain):
                        c_id = item["contig"]
                        c_orient = item["orient"]
                        c_len = max(1, item["bp_length"])
                        obj_end = obj_pos + c_len - 1
                        f.write(f"{obj_name}\t{obj_pos}\t{obj_end}\t{part_num}\tW\t{c_id}\t1\t{c_len}\t{c_orient}\n")
                        obj_pos = obj_end + 1
                        part_num += 1
                        if idx_c < len(chain) - 1:
                            gap_bp = 100
                            gap_end = obj_pos + gap_bp - 1
                            f.write(f"{obj_name}\t{obj_pos}\t{gap_end}\t{part_num}\tU\t{gap_bp}\tscaffold\tyes\talign_genus\n")
                            obj_pos = gap_end + 1
                            part_num += 1
                for u_item in sdata.get("unplaced", []):
                    c_id = u_item["contig"]
                    c_len = max(1, u_item["bp_length"])
                    obj_name = f"{g_id}_unplaced_{c_id}"
                    f.write(f"{obj_name}\t1\t{c_len}\t1\tW\t{c_id}\t1\t{c_len}\t+\n")

        # 2c. Mauve Contig Mover Compatible Ordering Report (_mauve_contigs.tab)
        with open(f"{prefix}_mauve_contigs.tab", 'w') as f:
            f.write("# Mauve Contig Mover compatible contig ordering and orientation report\n")
            f.write("Ordered Contigs\n")
            f.write("type\tlabel\tstrand\tleft_end\tright_end\tgenome_id\tscaffold_id\tjoin_to_next\n")
            for g_id, sdata in getattr(self, "genome_superscaffolds", {}).items():
                for idx_s, scaf in enumerate(sdata.get("scaffolds", []), 1):
                    scaf_id = f"{g_id}_scaffold_{idx_s}" + ("_circular" if scaf["topology"] == "circular" else "")
                    for item in scaf["chain"]:
                        strand_str = "forward" if item["orient"] == "+" else "reverse"
                        f.write(f"contig\t{item['contig']}\t{strand_str}\t{item['left_end']}\t{item['right_end']}\t{g_id}\t{scaf_id}\t{item['next_join_type']}\n")
            f.write("\nContigs with conflicting ordering information\n")
            f.write("type\tlabel\tstrand\tleft_end\tright_end\tgenome_id\tconflict_details\n")
            for g_id, sdata in getattr(self, "genome_superscaffolds", {}).items():
                for c_item in sdata.get("conflicting", []):
                    strand_str = "forward" if c_item["orient"] == "+" else "reverse"
                    f.write(f"contig\t{c_item['contig']}\t{strand_str}\t{c_item['left_end']}\t{c_item['right_end']}\t{g_id}\t{c_item['details']}\n")
            f.write("\nUnordered Contigs\n")
            f.write("type\tlabel\tstrand\tleft_end\tright_end\tgenome_id\n")
            for g_id, sdata in getattr(self, "genome_superscaffolds", {}).items():
                for u_item in sdata.get("unplaced", []):
                    f.write(f"contig\t{u_item['contig']}\tforward\t{u_item['left_end']}\t{u_item['right_end']}\t{g_id}\n")

        # 3. Mobilized Genes / Dispersed Paralogs
        with open(f"{prefix}_mobilized_gene_families.tsv", 'w') as f:
            writer = csv.writer(f, delimiter='\t')
            writer.writerow(["CNV_Cluster_ID", "Protein_Family", "Function", "Total_Copies", "Replicons_Involved"])
            for n, d in self.pg_graph.nodes(data=True):
                if d.get("repeat_ambiguity_fragmentation") or d.get("remote_cnv"):
                    cluster_id = d.get("cnv_cluster_id", 0)
                    fam = d.get("family", "")
                    func = d.get("label", "")
                    
                    replicons = set()
                    copies = 0
                    for g_id, c_dict in d.get("features", {}).items():
                        if g_id in ["info", "md5", "start", "end"]: continue
                        for c_id, f_list in c_dict.items():
                            replicons.add(c_id)
                            copies += len(f_list)
                    writer.writerow([cluster_id, fam, func, copies, ",".join(replicons)])

        # 4. Structural Variants & Junctions
        sv_junction_flags = [
            "breakpoint_junction",
            "inter_contig_rearrangement",
            "intra_contig_rearrangement",
            "bridge_junction",
            "alt_path_junction",
            "repeat_fragmentation_junction",
            "repeat_ambiguity_detour"
        ]
        with open(f"{prefix}_structural_variants.tsv", 'w') as f:
            writer = csv.writer(f, delimiter='\t')
            writer.writerow(["Junction_Type", "Node_U_Family", "Node_V_Family", "Divergent_Genomes", "Consensus_Support_Weight"])
            for u, v, d in self.pg_graph.edges(data=True):
                active_jts = [flag for flag in sv_junction_flags if d.get(flag)]
                if not active_jts and d.get("junction_type"):
                    active_jts = [d.get("junction_type")]
                if active_jts:
                    jt = ",".join(active_jts)
                    u_fam = self.pg_graph.nodes[u].get('family', str(u))
                    v_fam = self.pg_graph.nodes[v].get('family', str(v))
                    sv_ents = d.get("sv_entities", "")
                    weight = d.get("weight", 0.0)
                    writer.writerow([jt, u_fam, v_fam, sv_ents, f"{weight:.4f}"])

        # 5. Superbubbles Catalog
        if hasattr(self, 'completed_superbubbles'):
            with open(f"{prefix}_superbubbles.tsv", 'w') as f:
                writer = csv.writer(f, delimiter='\t')
                writer.writerow(["Superbubble_ID", "Entry_Node_Family", "Exit_Node_Family", "Total_Allelic_Paths", "Max_Path_Length", "Internal_Genes"])
                for bid, bubble in enumerate(self.completed_superbubbles, 1):
                    entry_n = bubble['origin']
                    paths = bubble['winning_paths']
                    if not paths: continue
                    exit_n = paths[0][-1]
                    
                    entry_fam = self.pg_graph.nodes[entry_n].get("family", str(entry_n))
                    exit_fam = self.pg_graph.nodes[exit_n].get("family", str(exit_n))
                    
                    max_len = max(len(p) for p in paths)
                    internal_genes = set()
                    for p in paths:
                        for internal_n in p[:-1]: # Don't list the exit node as internal
                            internal_genes.add(self.pg_graph.nodes[internal_n].get("family", str(internal_n)))
                            
                    writer.writerow([bid, entry_fam, exit_fam, len(paths), max_len, ",".join(internal_genes)])

        # 6. Mauve-Viewer Compatible Whole-Genome Synteny Alignment JSON (_alignment.json)
        self.export_mauve_alignment_json(f"{prefix}_alignment.json")

    def getTaxaIndicator(self, feature_id, mode="name"):
            if mode=="name":
                string_part = 0
                if self.diversity == "genus":
                    string_part =0
                elif self.diversity == "species":
                    string_part = 1
                cur_taxa =self.feature_index[feature_id].organism.split()[string_part]
                return cur_taxa

    def trackDiversity(self, feature_id, tracking_dict):
        taxa = self.getTaxaIndicator(feature_id)
        tracking_dict.setdefault(taxa, 0)
        tracking_dict[taxa]+=1

    def calcDiversity(self, cur_profile):
        #taxa=self.getTaxaIndicator(feature_id)
        diversity = float(len(cur_profile.keys()))/float(len(self.all_diversity.keys()))
        return diversity

    def detect_and_annotate_superbubbles(self, max_depth=50):
        """
        TFS Superbubble Search.
        "Homebase" explores the graph using TFS (weight-prioritized DFS), 
        carrying "Hunts" (minority threads) as passengers.
        Prevents combinatorial explosion by stopping hunts upon reconvergence 
        and only spawning hunts in unvisited territory.
        """
        import heapq

        logging.warning("Detecting superbubbles via TFS Bounded Hunts...")
        UG = self.get_undirected_pg_graph()

        non_genome_keys = {'info', 'md5', 'start', 'end'}
        node_genomes = {
            n: frozenset(self.pg_graph.nodes[n].get('features', {}).keys() - non_genome_keys)
            for n in self.pg_graph.nodes()
        }
        edge_genomes_map = {}
        for u, v, d in UG.edges(data=True):
            eg = frozenset(d.get('genomes', ()))
            edge_genomes_map[(u, v)] = eg
            edge_genomes_map[(v, u)] = eg

        # Pre-sort neighbors descending by edge genome support once (preserving exact UG.neighbors tie order)
        sorted_adj = {}
        raw_neighbors = {}
        for n in self.pg_graph.nodes():
            nbrs = list(UG.neighbors(n))
            raw_neighbors[n] = nbrs
            sw = [(s, len(edge_genomes_map[(n, s)]), edge_genomes_map[(n, s)]) for s in nbrs]
            sw.sort(key=lambda x: x[1], reverse=True)
            sorted_adj[n] = sw

        feat_to_idx = [0] * len(self.feature_index)
        for contigs in self.replicon_map.values():
            for f_arr in contigs.values():
                for idx, f_id in enumerate(f_arr):
                    feat_to_idx[f_id] = idx

        def get_projected_highway_scores(cv_node, highway_genomes, budget=max_depth):
            target_nodes = collections.defaultdict(set)
            feat_dict = self.pg_graph.nodes[cv_node].get('features', {})
            for g in highway_genomes:
                if g in feat_dict:
                    for c_id, f_list in feat_dict[g].items():
                        f_arr = self.replicon_map[g][c_id]
                        f_len = len(f_arr)
                        for f_id in f_list:
                            start_idx = feat_to_idx[f_id]

                            # --- Project Forward AND Backward to handle Inversions ---
                            end_fwd = min(f_len, start_idx + budget + 1)
                            for i in range(start_idx + 1, end_fwd):
                                nxt_pg = self.feature_index[f_arr[i]].pg_assignment
                                if nxt_pg is not None:
                                    target_nodes[nxt_pg].add(g)
                            end_bwd = max(-1, start_idx - budget - 1)
                            for i in range(start_idx - 1, end_bwd, -1):
                                nxt_pg = self.feature_index[f_arr[i]].pg_assignment
                                if nxt_pg is not None:
                                    target_nodes[nxt_pg].add(g)
            return {k: len(v) for k, v in target_nodes.items()}

        class HuntState:
            __slots__ = (
                "origin",
                "highway_genomes",
                "highway_len",
                "target_scores",
                "budget",
                "best_score",
                "current_path",
                "best_path",
            )

            def __init__(self, origin, highway_genomes, highway_len, target_scores, budget):
                self.origin = origin
                self.highway_genomes = highway_genomes
                self.highway_len = highway_len
                self.target_scores = target_scores
                self.budget = budget
                self.best_score = 0
                self.current_path = []
                self.best_path = []

            def clone(self):
                new_hunt = HuntState(
                    self.origin,
                    self.highway_genomes,
                    self.highway_len,
                    self.target_scores,
                    self.budget,
                )
                new_hunt.best_score = self.best_score
                new_hunt.current_path = self.current_path.copy()
                # best_path is never mutated in place (replaced by .copy() on improvement)
                new_hunt.best_path = self.best_path
                return new_hunt

        class VisitPack:
            __slots__ = ("node", "incoming_hunts", "visited", "added_to_dfs", "children", "returned_hunts")

            def __init__(self, node, incoming_hunts):
                self.node = node
                self.incoming_hunts = incoming_hunts
                self.visited = False
                self.added_to_dfs = False
                self.children = []
                self.returned_hunts = []

        visited_global = set()
        hunt_memo = {}  # (node, hunt_origin) -> max_budget_seen
        completed_bubbles = []

        # Sort nodes by weight to prioritize starting the Homebase on the Core Highways
        sorted_nodes = sorted(self.pg_graph.nodes(), key=lambda n: len(node_genomes[n]), reverse=True)

        for start_node in sorted_nodes:
            if start_node in visited_global:
                continue

            # Maintain the active DFS ancestor set in O(1) on enter/exit instead of O(|dfs_path|) set copies per push
            active_dfs_path = set()
            stack = [VisitPack(start_node, [])]

            while stack:
                cv = stack.pop()

                if not cv.visited:
                    cv.visited = True
                    cv_node = cv.node
                    if cv_node not in active_dfs_path:
                        active_dfs_path.add(cv_node)
                        cv.added_to_dfs = True

                    # Check if we are treading on previously mapped territory
                    is_new_territory = cv_node not in visited_global
                    if is_new_territory:
                        visited_global.add(cv_node)

                    active_hunts_to_pass = []

                    # 1. Evaluate Incoming Hunts (The Passengers)
                    for hunt in cv.incoming_hunts:
                        hunt.current_path.append(cv_node)
                        hunt.budget -= 1

                        # Check the Projected Target Mass
                        intersect_score = hunt.target_scores.get(cv_node, 0)
                        if intersect_score > hunt.best_score:
                            # STRICTLY GREATER THAN: Freezes the path at the FIRST node
                            # of maximum convergence, ignoring the rest of the highway tail.
                            hunt.best_score = intersect_score
                            hunt.best_path = hunt.current_path.copy()

                        # We only early-resolve if we hit exactly 100%.
                        # Otherwise, keep exploring the budget to find the bulk merge!
                        is_100_percent = (intersect_score == hunt.highway_len)

                        if hunt.budget > 0 and not is_100_percent:
                            memo_key = (cv_node, hunt.origin)
                            if hunt.budget > hunt_memo.get(memo_key, -1):
                                hunt_memo[memo_key] = hunt.budget
                                active_hunts_to_pass.append(hunt)
                            else:
                                cv.returned_hunts.append(hunt)  # Pruned
                        else:
                            cv.returned_hunts.append(hunt)  # Budget exhausted or 100% resolved

                    # 2. Check for Divergence
                    valid_succ = [item for item in sorted_adj[cv_node] if item[0] not in active_dfs_path]
                    stack.append(cv)  # Re-push for bottom-up

                    # Precompute new dirt-road hunt projection at most once per branching node
                    has_branch_in_new = (is_new_territory and len(valid_succ) > 1)
                    heaviest_succ_id = valid_succ[0][0] if has_branch_in_new else None
                    heaviest_fp = valid_succ[0][2] if has_branch_in_new else None
                    spawned_target_scores = None
                    can_spawn_here = False
                    if has_branch_in_new and len(heaviest_fp) > 0:
                        if not any(heaviest_fp.issubset(ah.highway_genomes) for ah in active_hunts_to_pass):
                            can_spawn_here = True
                            spawned_target_scores = get_projected_highway_scores(cv_node, heaviest_fp, max_depth)

                    # 3. Prepare Children
                    passed_hunts = set()
                    for succ, weight, edge_gens in reversed(valid_succ):
                        hunts_for_child = []
                        for h in active_hunts_to_pass:
                            if not edge_gens.issubset(h.highway_genomes):
                                hunts_for_child.append(h.clone())
                                passed_hunts.add(h)

                        # ONLY spawn new scouts down the dirt road in unvisited territory
                        if can_spawn_here and succ != heaviest_succ_id:
                            new_hunt = HuntState(
                                origin=cv_node,
                                highway_genomes=heaviest_fp,
                                highway_len=len(heaviest_fp),
                                target_scores=spawned_target_scores,
                                budget=max_depth,
                            )
                            hunts_for_child.append(new_hunt)

                        if succ not in visited_global or hunts_for_child:
                            child_pack = VisitPack(succ, hunts_for_child)
                            cv.children.append(child_pack)
                            stack.append(child_pack)

                    for h in active_hunts_to_pass:
                        if h not in passed_hunts:
                            cv.returned_hunts.append(h)

                else:
                    # ---------------------------------------------------------
                    # BOTTOM-UP / TAIL-END RECURSION
                    # ---------------------------------------------------------
                    cv_node = cv.node
                    if cv.added_to_dfs:
                        active_dfs_path.remove(cv_node)

                    for child in cv.children:
                        cv.returned_hunts.extend(child.returned_hunts)

                    hunts_to_pass_up = []
                    my_hunts = []
                    for h in cv.returned_hunts:
                        if h.origin == cv_node:
                            my_hunts.append(h)
                        else:
                            hunts_to_pass_up.append(h)

                    if my_hunts:
                        # 1. Grab all hunts that successfully found at least 50% of the highway
                        winning_hunts = [
                            h for h in my_hunts
                            if h.best_score > 0 and h.best_score >= (h.highway_len * 0.5)
                        ]

                        if winning_hunts:
                            # 2. What was the absolute best convergence any scout found?
                            max_score = max(h.best_score for h in winning_hunts)
                            best_hunts = [h for h in winning_hunts if h.best_score == max_score]

                            # 3. Group them by their agreed Exit Node
                            exit_groups = {}
                            for h in best_hunts:
                                exit_node = h.best_path[-1]
                                exit_groups.setdefault(exit_node, []).append(h.best_path)

                            # 4. Highway Backfill and Bubble Annotation
                            for exit_node, paths in exit_groups.items():
                                highway_path = []
                                highway_genomes = winning_hunts[0].highway_genomes

                                # Find the highest-support shortest path matching highway_genomes from cv_node to exit_node
                                hq = [(-len(highway_genomes), 0, 0, cv_node, [])]
                                best_seen = {cv_node: (len(highway_genomes), 0)}
                                while hq:
                                    neg_min_ov, hops, neg_tot_ov, curr_n, c_path = heapq.heappop(hq)
                                    if curr_n == exit_node:
                                        highway_path = c_path
                                        break
                                    if hops >= max_depth:
                                        continue
                                    min_ov = -neg_min_ov
                                    tot_ov = -neg_tot_ov
                                    for s in raw_neighbors[curr_n]:
                                        if s == cv_node or s in c_path:
                                            continue
                                        ov = len(edge_genomes_map[(curr_n, s)].intersection(highway_genomes))
                                        if ov == 0:
                                            continue
                                        nxt_min_ov = min(min_ov, ov)
                                        nxt_hops = hops + 1
                                        prev_best = best_seen.get(s)
                                        if prev_best is None or (nxt_min_ov, -nxt_hops) > (prev_best[0], -prev_best[1]):
                                            best_seen[s] = (nxt_min_ov, nxt_hops)
                                            heapq.heappush(hq, (-nxt_min_ov, nxt_hops, -(tot_ov + ov), s, c_path + [s]))

                                if highway_path and highway_path[-1] == exit_node:
                                    paths.append(highway_path)

                                completed_bubbles.append({
                                    'origin': cv_node,
                                    'winning_paths': paths
                                })

                    cv.returned_hunts = hunts_to_pass_up

        # 5. Annotate Graph
        for n in self.pg_graph.nodes:
            self.pg_graph.nodes[n].setdefault('superbubble_id', set())
            self.pg_graph.nodes[n]['is_superbubble'] = False
        for u, v, d in self.pg_graph.edges(data=True):
            d.setdefault('superbubble_id', set())
            d['is_superbubble'] = False
            
        for bid, bubble in enumerate(completed_bubbles, 1):
                origin = bubble['origin']
                for path in bubble['winning_paths']:
                    
                    full_path = [origin] + path
                    
                    # Tag only the Internal variant nodes (path[:-1]), leaving Entry/Exit pinch-point anchors clean
                    for n in path[:-1]:
                        self.pg_graph.nodes[n]['superbubble_id'].add(bid)
                        self.pg_graph.nodes[n]['is_superbubble'] = True
                    for i in range(len(full_path)-1):
                        u, v = full_path[i], full_path[i+1]
                        # Tag both directions for undirected UI compatibility
                        if self.pg_graph.has_edge(u, v):
                            self.pg_graph.edges[u, v]['superbubble_id'].add(bid)
                            self.pg_graph.edges[u, v]['is_superbubble'] = True
                        if self.pg_graph.has_edge(v, u):
                            self.pg_graph.edges[v, u]['superbubble_id'].add(bid)
                            self.pg_graph.edges[v, u]['is_superbubble'] = True
        self.completed_superbubbles = completed_bubbles # Save for TSV export
        logging.warning(f"Superbubble Detection: Found and annotated {len(completed_bubbles)} superbubbles.")    


    def flag_bridges(self):
        """
        Scans all walks to find stealth bridges and scaffolding gaps.
        Pass 1: Logs unique topological jumps, including direct-edge translocations.
        Pass 2: Uses Relative Dominance Shielding to protect fractured highways.
        Pass 3: Runs Contiguous Anchor Packet In-Line Scaffolding (direct abutment, gapped bridge, terminal overlap).
        """
        def is_terminal(feat_id):
            feat = self.feature_index[feat_id]
            contig_array = self.replicon_map[feat.genome_id][feat.contig_id]
            return (contig_array[0] == feat_id) or (contig_array[-1] == feat_id)

        def get_terminal_contigs(target_genome, pg_node):
            term_c = set()
            feat_dict = self.pg_graph.nodes[pg_node].get('features', {})
            if target_genome in feat_dict:
                for c_id, f_list in feat_dict[target_genome].items():
                    if any(is_terminal(f) for f in f_list):
                        term_c.add(c_id)
            return term_c

        discovered_paths = {}
        

        # ---------------------------------------------------------
        # PASS 1: DISCOVERY
        # ---------------------------------------------------------
        for walker_genome, contigs in self.replicon_map.items():
            for contig_id, feature_array in contigs.items():
                
                last_seen = {} 

                for walk_idx, feature_id in enumerate(feature_array):
                    current_node = self.feature_index[feature_id].pg_assignment
                    if current_node is None: 
                        continue
                    
                    current_cnv = self.pg_graph.nodes[current_node].get('cnv_cluster_id', 0)
                    target_genomes = set(self.pg_graph.nodes[current_node].get('features', {}).keys()) - {'info', 'md5', 'start', 'end'}

                    for target_genome in target_genomes:
                        if target_genome == walker_genome: 
                            continue

                        if target_genome in last_seen:
                            prev = last_seen[target_genome]
                            gap_length = walk_idx - prev['walk_idx'] - 1
                            prev_node = prev['pg_node']
                            
                            # Check for Direct Edge Drop-outs
                            is_direct_dropout = False
                            if gap_length == 0:
                                edge_traversed = False
                                for dir_e in [(prev_node, current_node), (current_node, prev_node)]:
                                    if self.pg_graph.has_edge(*dir_e):
                                        if target_genome in self.pg_graph.edges[dir_e].get('genomes', set()):
                                            edge_traversed = True
                                            break
                                if not edge_traversed:
                                    is_direct_dropout = True
                            
                            # Target dropped out!
                            if gap_length > 0 or is_direct_dropout:
                                prev_cnv = self.pg_graph.nodes[prev_node].get('cnv_cluster_id', 0)

                                if current_cnv == prev_cnv and current_cnv != 0:
                                    continue

                                prev_term_contigs = get_terminal_contigs(target_genome, prev_node)
                                curr_term_contigs = get_terminal_contigs(target_genome, current_node)

                                bridge_features = feature_array[prev['walk_idx']+1 : walk_idx]
                                bridge_nodes = [self.feature_index[f].pg_assignment for f in bridge_features if self.feature_index[f].pg_assignment is not None]
                                
                                path_sequence = [prev_node] + bridge_nodes + [current_node]
                                path_edges = tuple((path_sequence[i], path_sequence[i+1]) for i in range(len(path_sequence)-1))

                                if path_edges not in discovered_paths:
                                    discovered_paths[path_edges] = {
                                        'u': prev_node,
                                        'w': current_node,
                                        'bridge_nodes': set(bridge_nodes),
                                        'path_edges': path_edges,
                                        'broken_targets': set(),
                                        'non_terminal_targets': set(),
                                        'walkers': set()
                                    }
                                
                                discovered_paths[path_edges]['walkers'].add(walker_genome)
                                
                                if prev_term_contigs and curr_term_contigs:
                                    # Only flag as a broken scaffold target if the terminal features sit on DISTINCT contigs (C1 != C2).
                                    # If C1 == C2 and bridge_nodes is non-empty (gap >= 1), the span crosses the linearized origin of C1
                                    # (or closes a gapped single-contig circle), so include target_genome in non_terminal_targets so
                                    # any accessory island / indel / superbubble at the origin is still annotated!
                                    if any(c1 != c2 for c1 in prev_term_contigs for c2 in curr_term_contigs):
                                        discovered_paths[path_edges]['broken_targets'].add(target_genome)
                                    elif bridge_nodes:
                                        discovered_paths[path_edges]['non_terminal_targets'].add(target_genome)
                                else:
                                    discovered_paths[path_edges]['non_terminal_targets'].add(target_genome)

                        last_seen[target_genome] = {'pg_node': current_node, 'walk_idx': walk_idx}

        # ---------------------------------------------------------
        # PASS 2: RESOLUTION (DOMINANCE SHIELDING)
        # ---------------------------------------------------------
        alt_path_count = 0
        translocation_bridge_count = 0
        scaffold_count = 0
        alt_path_event_id = 1
        bridge_event_id = 1
        max_local_window = 50

        def normalize_path(path_tuple):
            # Normalize directional paths so Forward and Reverse count as the same Highway
            if path_tuple and path_tuple[0][0] > path_tuple[-1][-1]:
                return tuple((e[1], e[0]) for e in reversed(path_tuple))
            return path_tuple

        # 1. Pre-calculate the maximum combined (Fwd+Rev) support for every (U, W) bubble
        max_supports = {}
        path_supports = {} 
        has_direct_empty_site = set()
        max_island_nodes = 150
        
        for data in discovered_paths.values():
            u, w = data['u'], data['w']
            norm_uw = tuple(sorted([u, w]))
            norm_path = normalize_path(data['path_edges'])
            
            path_supports[norm_path] = path_supports.get(norm_path, 0) + len(data['walkers'])
            
            if path_supports[norm_path] > max_supports.get(norm_uw, 0):
                max_supports[norm_uw] = path_supports[norm_path]
                
            if not data['bridge_nodes'] and data['non_terminal_targets']:
                has_direct_empty_site.add(norm_uw)

        # Helper for direction-agnostic edge support
        def get_bidirectional_support(n1, n2):
            gens = set()
            if self.pg_graph.has_edge(n1, n2):
                gens.update(self.pg_graph.edges[n1, n2].get('genomes', set()))
            if self.pg_graph.has_edge(n2, n1):
                gens.update(self.pg_graph.edges[n2, n1].get('genomes', set()))
            return len(gens)

        # 2. Resolve the Bridges
        for path_edges, data in discovered_paths.items():
            u = data['u']
            w = data['w']
            bridge_nodes = data['bridge_nodes']
            broken_targets = data['broken_targets']
            non_terminal_targets = data['non_terminal_targets']
            
            norm_uw = tuple(sorted([u, w]))
            dominant_support = max_supports.get(norm_uw, 1)
            this_path_support = path_supports.get(normalize_path(path_edges), len(data['walkers']))
            
            # The threshold is strictly less than the dominant path, unless the dominant path is just 1
            shield_threshold = dominant_support - 1 if dominant_support > 1 else 1

            # Ensure every step of the candidate bridge/island path actually exists in pg_graph.
            # Prevents open-ended spurs with unbridged gaps in pg_graph from being tagged as closed bridges/islands.
            if not all(self.pg_graph.has_edge(e[0], e[1]) or self.pg_graph.has_edge(e[1], e[0]) for e in path_edges):
                continue

            # If there are no internal nodes between U and W, it is a 0-gap direct jump (handled for scaffolds by detect_inline_scaffolds and SVs by tag_structural_variants).
            if not bridge_nodes:
                continue

            # Option 3A: If (U, W) also has a non-terminal direct adjacency path (empty integration site U -> W)
            # and this path is a bounded insertion (<= max_island_nodes), allow flagging the island even if >50% prevalence
            if norm_uw in has_direct_empty_site and len(bridge_nodes) <= max_island_nodes:
                shield_threshold = max(shield_threshold, this_path_support)

            if broken_targets:
                scaffold_count += 1
                # 1. Tag the nodes
                for n in bridge_nodes:
                    self.pg_graph.nodes[n]['is_scaffold_path'] = True
                
                # 2. Tag the edges of the path!
                # path_edges is a tuple of edges: ((u, x), (x, y), (y, w))
                target_str = ",".join(sorted(broken_targets))
                for edge in path_edges:
                    for direction in [(edge[0], edge[1]), (edge[1], edge[0])]:
                        if self.pg_graph.has_edge(*direction):
                            self.pg_graph.edges[direction]['is_scaffold_path'] = True
                            existing_ent = self.pg_graph.edges[direction].get('scaffold_entities', '')
                            merged_ent = set(existing_ent.split(',')) - {''} if existing_ent else set()
                            merged_ent.update(broken_targets)
                            self.pg_graph.edges[direction]['scaffold_entities'] = ",".join(sorted(merged_ent))

            if non_terminal_targets:
                # Never cherry-pick contig dropouts inside the dominant highway as subordinate bridges/islands
                if this_path_support > shield_threshold:
                    continue

                # Superbubble check: if u and w share a superbubble, this is a local detour, not a translocation
                u_bubbles = set(self.pg_graph.nodes[u].get('superbubble_id', set()))
                for _, _, ed in self.pg_graph.out_edges(u, data=True):
                    u_bubbles.update(ed.get('superbubble_id', set()))
                for _, _, ed in self.pg_graph.in_edges(u, data=True):
                    u_bubbles.update(ed.get('superbubble_id', set()))

                w_bubbles = set(self.pg_graph.nodes[w].get('superbubble_id', set()))
                for _, _, ed in self.pg_graph.out_edges(w, data=True):
                    w_bubbles.update(ed.get('superbubble_id', set()))
                for _, _, ed in self.pg_graph.in_edges(w, data=True):
                    w_bubbles.update(ed.get('superbubble_id', set()))
                
                # If U and W share a superbubble ID, this path forms a closed
                # topological loop (a local detour/hotspot).
                if bool(u_bubbles & w_bubbles):
                    continue

                # Node-Level Check: Identify nodes unique to the bridge/island
                # Exclude tandem repeat copies sharing a non-zero cnv_cluster_id with flanking anchors u or w
                u_cnv = self.pg_graph.nodes[u].get('cnv_cluster_id', 0)
                w_cnv = self.pg_graph.nodes[w].get('cnv_cluster_id', 0)
                flank_cnvs = {c for c in (u_cnv, w_cnv) if c and c != 0}
                non_cnv_bridge_nodes = []
                true_bridge_nodes = []
                for n in bridge_nodes:
                    n_cnv = self.pg_graph.nodes[n].get('cnv_cluster_id', 0)
                    if n_cnv and n_cnv in flank_cnvs:
                        continue
                    non_cnv_bridge_nodes.append(n)
                    n_gens = set(self.pg_graph.nodes[n].get('features', {}).keys()) - {'info', 'md5', 'start', 'end'}
                    if len(n_gens) <= shield_threshold:
                        true_bridge_nodes.append(n)

                # Guardrail 1: An elementary accessory island or bridge must contain >= 1 unique internal bridge node
                # and must not jump over intermediate conserved backbone nodes (which belong to separate elementary spans).
                if not true_bridge_nodes or len(true_bridge_nodes) < len(non_cnv_bridge_nodes):
                    continue

                # Guardrail 2: Do not double-tag paths whose internal nodes are already classified as a superbubble.
                if all(self.pg_graph.nodes[n].get('is_superbubble') for n in true_bridge_nodes):
                    continue

                # Edge-Level Check: Identify edges unique to the bridge/island
                true_bridge_edges = []
                for e in path_edges:
                    support = get_bidirectional_support(e[0], e[1])
                    if support <= shield_threshold:
                        true_bridge_edges.append(e)

                # Distinguish Local Collinear Accessory Islands vs. Cross-Locus / Replicon Bridges
                # based on where flanking anchors U and W sit in the reference target genomes (independent of major_block).
                walkers = data['walkers']
                path_edge_set = {(e[0], e[1]) for e in path_edges} | {(e[1], e[0]) for e in path_edges}

                def shares_flank_with_walker(anchor_node, target_gen):
                    for _, nbr, ed in self.pg_graph.out_edges(anchor_node, data=True):
                        if (anchor_node, nbr) not in path_edge_set:
                            eg = ed.get('genomes', set())
                            if target_gen in eg and (eg & walkers):
                                return True
                    for nbr, _, ed in self.pg_graph.in_edges(anchor_node, data=True):
                        if (nbr, anchor_node) not in path_edge_set:
                            eg = ed.get('genomes', set())
                            if target_gen in eg and (eg & walkers):
                                return True
                    return False

                local_collinear_count = 0
                cross_locus_count = 0
                u_feat_all = self.pg_graph.nodes[u].get('features', {})
                w_feat_all = self.pg_graph.nodes[w].get('features', {})
                for t_gen in non_terminal_targets:
                    u_cdict = u_feat_all.get(t_gen, {})
                    w_cdict = w_feat_all.get(t_gen, {})
                    if not isinstance(u_cdict, dict) or not isinstance(w_cdict, dict):
                        continue
                    shared_contigs = set(u_cdict.keys()) & set(w_cdict.keys())
                    is_local_collinear = False
                    for c_id in shared_contigs:
                        c_len = len(self.replicon_map.get(t_gen, {}).get(c_id, []))
                        for fu in u_cdict[c_id]:
                            for fw in w_cdict[c_id]:
                                raw_dist = abs(int(fu) - int(fw))
                                circ_dist = min(raw_dist, max(0, c_len - raw_dist)) if c_len > 0 else raw_dist
                                if circ_dist <= max_local_window:
                                    is_local_collinear = True
                                    break
                            if is_local_collinear:
                                break
                        if is_local_collinear:
                            break
                    if is_local_collinear:
                        if len(bridge_nodes) <= max_island_nodes:
                            local_collinear_count += 1
                    elif len(bridge_nodes) <= max_local_window and shares_flank_with_walker(u, t_gen) and shares_flank_with_walker(w, t_gen):
                        cross_locus_count += 1

                if local_collinear_count == 0 and cross_locus_count == 0:
                    continue

                is_translocation_bridge = (cross_locus_count > local_collinear_count)
                if is_translocation_bridge and cross_locus_count <= this_path_support:
                    continue

                if is_translocation_bridge:
                    for n in true_bridge_nodes:
                        self.pg_graph.nodes[n]['translocation_bridge'] = True
                        ev_set = self.pg_graph.nodes[n].get('bridge_event_id')
                        if not isinstance(ev_set, set):
                            ev_set = {ev_set} if ev_set is not None else set()
                        ev_set.add(bridge_event_id)
                        self.pg_graph.nodes[n]['bridge_event_id'] = ev_set

                    for e in true_bridge_edges:
                        for direction in [(e[0], e[1]), (e[1], e[0])]:
                            if self.pg_graph.has_edge(*direction):
                                ed = self.pg_graph.edges[direction]
                                ed['translocation_bridge'] = True
                                ev_set = ed.get('bridge_event_id')
                                if not isinstance(ev_set, set):
                                    ev_set = {ev_set} if ev_set is not None else set()
                                ev_set.add(bridge_event_id)
                                ed['bridge_event_id'] = ev_set
                                ed.pop('intra_contig_rearrangement', None)
                                ed.pop('inter_contig_rearrangement', None)

                    if true_bridge_edges:
                        translocation_bridge_count += 1
                        for j_edge in ([true_bridge_edges[0]] + ([true_bridge_edges[-1]] if len(true_bridge_edges) > 1 else [])):
                            for direction in [(j_edge[0], j_edge[1]), (j_edge[1], j_edge[0])]:
                                if self.pg_graph.has_edge(*direction):
                                    ed = self.pg_graph.edges[direction]
                                    ed['bridge_junction'] = True
                                    ed.pop('intra_contig_rearrangement', None)
                                    ed.pop('inter_contig_rearrangement', None)

                    bridge_event_id += 1
                else:
                    for n in true_bridge_nodes:
                        self.pg_graph.nodes[n]['alternative_path'] = True
                        ev_set = self.pg_graph.nodes[n].get('alt_path_event_id')
                        if not isinstance(ev_set, set):
                            ev_set = {ev_set} if ev_set is not None else set()
                        ev_set.add(alt_path_event_id)
                        self.pg_graph.nodes[n]['alt_path_event_id'] = ev_set

                    for e in true_bridge_edges:
                        for direction in [(e[0], e[1]), (e[1], e[0])]:
                            if self.pg_graph.has_edge(*direction):
                                ed = self.pg_graph.edges[direction]
                                ed['alternative_path'] = True
                                ev_set = ed.get('alt_path_event_id')
                                if not isinstance(ev_set, set):
                                    ev_set = {ev_set} if ev_set is not None else set()
                                ev_set.add(alt_path_event_id)
                                ed['alt_path_event_id'] = ev_set
                                ed.pop('intra_contig_rearrangement', None)
                                ed.pop('inter_contig_rearrangement', None)

                    if true_bridge_edges:
                        alt_path_count += 1
                        for j_edge in ([true_bridge_edges[0]] + ([true_bridge_edges[-1]] if len(true_bridge_edges) > 1 else [])):
                            for direction in [(j_edge[0], j_edge[1]), (j_edge[1], j_edge[0])]:
                                if self.pg_graph.has_edge(*direction):
                                    ed = self.pg_graph.edges[direction]
                                    ed['alt_path_junction'] = True
                                    ed.pop('intra_contig_rearrangement', None)
                                    ed.pop('inter_contig_rearrangement', None)
                        # Also protect any direct empty-site bypass edge (u, w) between the island's flanking anchors from being flagged as a rearrangement junction
                        if not hasattr(self, 'island_anchor_pairs'):
                            self.island_anchor_pairs = set()
                        self.island_anchor_pairs.add(frozenset((u, w)))
                        for direction in [(u, w), (w, u)]:
                            if self.pg_graph.has_edge(*direction):
                                ed = self.pg_graph.edges[direction]
                                ed.pop('intra_contig_rearrangement', None)
                                ed.pop('inter_contig_rearrangement', None)

                    alt_path_event_id += 1

        # ---------------------------------------------------------
        # PASS 3: CONTIGUOUS ANCHOR PACKET IN-LINE SCAFFOLDING
        # ---------------------------------------------------------
        inline_scaffold_loci = self.detect_inline_scaffolds()
        scaffold_count = max(scaffold_count, inline_scaffold_loci)

        self.translocation_bridges_count = translocation_bridge_count
        logging.warning(f"Bridge & Island Detection: Tagged {alt_path_count} accessory islands, {translocation_bridge_count} translocation/replicon bridges, and {scaffold_count} scaffolding gaps.")
        return alt_path_count, scaffold_count

    def detect_inline_scaffolds(self, max_overhang=None, max_scaffold_gap=55, max_overlap=5):
        """
        Identifies general in-line contig scaffolds where two contig ends (C1 != C2) of a target genome
        are connected across reference genome walks via Contiguous Anchor Packets on both sides:
          1. direct_abutment (0-node gap: reference steps directly U -> W)
          2. gapped_bridge   (1..max_scaffold_gap nodes: reference steps U -> B_1..B_m -> W with no intervening target contig)
          3. terminal_overlap (1..max_overlap shared terminal anchor nodes between C1 and C2)
        Chains non-conflicting primary joins into ordered Superscaffolds for AGP, Mauve, and TSV export.
        """
        if max_overhang is None:
            max_overhang = 2 * self.ksize

        def flip_orient(o):
            return "-" if o == "+" else "+"

        def get_node_fam(nid):
            if nid in self.pg_graph.nodes:
                return str(self.pg_graph.nodes[nid].get("family") or self.pg_graph.nodes[nid].get("label") or nid)
            return str(nid)

        def add_node_event_id(nid, attr_name, ev_id):
            if nid not in self.pg_graph.nodes:
                return
            ev_set = self.pg_graph.nodes[nid].get(attr_name)
            if not isinstance(ev_set, set):
                ev_set = {ev_set} if ev_set is not None else set()
            ev_set.add(ev_id)
            self.pg_graph.nodes[nid][attr_name] = ev_set

        def tag_scaffold_edge(u_n, v_n, target_gen, ev_id):
            for direction in [(u_n, v_n), (v_n, u_n)]:
                if self.pg_graph.has_edge(*direction):
                    ed = self.pg_graph.edges[direction]
                    ed["is_scaffold_path"] = True
                    existing_ent = ed.get("scaffold_entities", "")
                    merged_ent = set(existing_ent.split(",")) - {""} if existing_ent else set()
                    merged_ent.add(target_gen)
                    ed["scaffold_entities"] = ",".join(sorted(merged_ent))
                    ev_set = ed.get("scaffold_event_id")
                    if not isinstance(ev_set, set):
                        ev_set = {ev_set} if ev_set is not None else set()
                    ev_set.add(ev_id)
                    ed["scaffold_event_id"] = ev_set

        # Precompute node walks and base-pair spans for all contigs in all genomes
        walks = {}
        contig_bp_bounds = {}
        for g_id, contigs in self.replicon_map.items():
            walks[g_id] = OrderedDict()
            contig_bp_bounds[g_id] = {}
            for c_id, feat_arr in contigs.items():
                nodes = []
                min_bp = None
                max_bp = None
                for f_id in feat_arr:
                    f_obj = self.feature_index[f_id]
                    if f_obj.start is not None and f_obj.end is not None:
                        s_bp = min(int(f_obj.start), int(f_obj.end))
                        e_bp = max(int(f_obj.start), int(f_obj.end))
                        if min_bp is None or s_bp < min_bp:
                            min_bp = s_bp
                        if max_bp is None or e_bp > max_bp:
                            max_bp = e_bp
                    if f_obj.pg_assignment is not None:
                        nodes.append(f_obj.pg_assignment)
                walks[g_id][c_id] = nodes
                if min_bp is None or max_bp is None:
                    min_bp, max_bp = 1, max(1, len(feat_arr) * 1000)
                contig_bp_bounds[g_id][c_id] = (min_bp, max_bp, max(1, max_bp - min_bp + 1))

        num_genomes = max(1.0, float(len(self.replicon_map)))
        self.inline_scaffold_joins = []
        self.genome_superscaffolds = OrderedDict()
        locus_to_event_id = {}
        next_event_id = 1

        for target_g, t_contigs in walks.items():
            if len(t_contigs) < 2:
                continue

            node_to_interior_contigs = collections.defaultdict(set)
            for cid, nodes in t_contigs.items():
                m = len(nodes)
                if m > 2 * max_overhang:
                    for n in nodes[max_overhang : m - max_overhang]:
                        node_to_interior_contigs[n].add(cid)
                elif m >= self.ksize:
                    for n in (nodes[1:-1] if m > 3 else nodes):
                        node_to_interior_contigs[n].add(cid)

            incoming_by_node = collections.defaultdict(list)
            outgoing_by_node = collections.defaultdict(list)
            for cid, nodes in t_contigs.items():
                m = len(nodes)
                if m < self.ksize:
                    continue
                min_pkt = min(self.ksize, m)
                max_t = min(max_overhang, m - min_pkt)
                for t in range(max_t + 1):
                    # Incoming (+) at 3p_tail
                    u_plus = nodes[m - 1 - t]
                    next_tip_plus = nodes[m - t] if t > 0 else None
                    pkt_plus = nodes[max(0, m - 1 - t - 9) : m - t]
                    incoming_by_node[u_plus].append((cid, "+", "3p_tail", t, pkt_plus, next_tip_plus))
                    # Incoming (-) at 5p_head
                    u_minus = nodes[t]
                    next_tip_minus = nodes[t - 1] if t > 0 else None
                    pkt_minus = list(reversed(nodes[t : min(m, t + 10)]))
                    incoming_by_node[u_minus].append((cid, "-", "5p_head", t, pkt_minus, next_tip_minus))
                    # Outgoing (+) at 5p_head
                    w_plus = nodes[t]
                    prev_tip_plus = nodes[t - 1] if t > 0 else None
                    pkt_out_plus = nodes[t : min(m, t + 10)]
                    outgoing_by_node[w_plus].append((cid, "+", "5p_head", t, pkt_out_plus, prev_tip_plus))
                    # Outgoing (-) at 3p_tail
                    w_minus = nodes[m - 1 - t]
                    prev_tip_minus = nodes[m - t] if t > 0 else None
                    pkt_out_minus = list(reversed(nodes[max(0, m - 1 - t - 9) : m - t]))
                    outgoing_by_node[w_minus].append((cid, "-", "3p_tail", t, pkt_out_minus, prev_tip_minus))

            best_per_endpair = {}
            for ref_g, r_contigs in walks.items():
                if ref_g == target_g:
                    continue
                for r_cid, r_nodes in r_contigs.items():
                    for dir_sign, rw in [("+", r_nodes), ("-", list(reversed(r_nodes)))]:
                        n_len = len(rw)
                        for i in range(n_len):
                            u = rw[i]
                            if u not in incoming_by_node:
                                continue
                            for c1, o1, end1, t1, pkt1, next_tip1 in incoming_by_node[u]:
                                if t1 > 0 and i + 1 < n_len and rw[i + 1] == next_tip1:
                                    continue
                                up_match = 0
                                for k in range(len(pkt1)):
                                    if i - k >= 0 and rw[i - k] == pkt1[-1 - k]:
                                        up_match += 1
                                    else:
                                        break
                                if up_match < min(self.ksize, len(pkt1)):
                                    continue
                                for gap in range(-min(max_overlap, up_match - 1), max_scaffold_gap + 1):
                                    j = i + 1 + gap
                                    if j < 0 or j >= n_len:
                                        continue
                                    if gap > 0:
                                        bridge_slice = rw[i + 1 : j]
                                        if any((node_to_interior_contigs[bn] - {c1}) for bn in bridge_slice):
                                            continue
                                    w = rw[j]
                                    if w not in outgoing_by_node:
                                        continue
                                    for c2, o2, end2, t2, pkt2, prev_tip2 in outgoing_by_node[w]:
                                        if c1 == c2:
                                            continue
                                        if t2 > 0 and j - 1 >= 0 and rw[j - 1] == prev_tip2:
                                            continue
                                        if gap > 0 and any(c2 in node_to_interior_contigs[bn] for bn in rw[i + 1 : j]):
                                            continue
                                        down_match = 0
                                        for k in range(len(pkt2)):
                                            if j + k < n_len and rw[j + k] == pkt2[k]:
                                                down_match += 1
                                            else:
                                                break
                                        if down_match < min(self.ksize, len(pkt2)):
                                            continue
                                        if gap < 0 and (-gap) >= min(up_match, down_match):
                                            continue

                                        # Verify graph connectivity across the join
                                        if gap >= 0:
                                            seq_check = rw[i : j + 1]
                                        else:
                                            seq_check = rw[max(0, j - 1) : min(n_len, i + 2)]
                                        if len(seq_check) >= 2 and not all(
                                            self.pg_graph.has_edge(seq_check[idx_s], seq_check[idx_s + 1])
                                            or self.pg_graph.has_edge(seq_check[idx_s + 1], seq_check[idx_s])
                                            for idx_s in range(len(seq_check) - 1)
                                        ):
                                            continue

                                        up_pkt_nodes = tuple(pkt1[-up_match:])
                                        dn_pkt_nodes = tuple(pkt2[:down_match])
                                        if gap < 0:
                                            bridge_or_ov_nodes = tuple(rw[j : i + 1])
                                            flank_before = rw[j - 1] if j - 1 >= 0 else None
                                            flank_after = rw[i + 1] if i + 1 < n_len else None
                                        elif gap == 0:
                                            bridge_or_ov_nodes = ()
                                            flank_before = u
                                            flank_after = w
                                        else:
                                            bridge_or_ov_nodes = tuple(rw[i + 1 : j])
                                            flank_before = u
                                            flank_after = w

                                        rev_o1 = flip_orient(o1)
                                        rev_o2 = flip_orient(o2)
                                        ep_fwd = (c1, o1, end1, c2, o2, end2)
                                        ep_rev = (c2, rev_o2, end2, c1, rev_o1, end1)
                                        if ep_fwd <= ep_rev:
                                            ep_key = ep_fwd
                                            u_k, w_k, t1_k, t2_k, up_k, dn_k = u, w, t1, t2, up_match, down_match
                                            up_nodes_k, dn_nodes_k = up_pkt_nodes, dn_pkt_nodes
                                            b_nodes_k = bridge_or_ov_nodes
                                            fb_k, fa_k = flank_before, flank_after
                                        else:
                                            ep_key = ep_rev
                                            u_k, w_k, t1_k, t2_k, up_k, dn_k = w, u, t2, t1, down_match, up_match
                                            up_nodes_k = tuple(reversed(dn_pkt_nodes))
                                            dn_nodes_k = tuple(reversed(up_pkt_nodes))
                                            b_nodes_k = tuple(reversed(bridge_or_ov_nodes))
                                            fb_k, fa_k = flank_after, flank_before

                                        rec = best_per_endpair.setdefault(ep_key, {"refs": set(), "best": None})
                                        rec["refs"].add(ref_g)
                                        cand = (
                                            -(t1_k + t2_k),
                                            -abs(gap),
                                            up_k + dn_k,
                                            gap,
                                            u_k,
                                            w_k,
                                            t1_k,
                                            t2_k,
                                            up_k,
                                            dn_k,
                                            up_nodes_k,
                                            dn_nodes_k,
                                            b_nodes_k,
                                            fb_k,
                                            fa_k
                                        )
                                        if rec["best"] is None or cand > rec["best"]:
                                            rec["best"] = cand

            # Rank candidate joins and greedily select primary non-branching joins per physical contig end
            ranked = sorted(
                best_per_endpair.items(),
                key=lambda x: (len(x[1]["refs"]), x[1]["best"][:3]),
                reverse=True
            )
            used_ends = set()
            next_step = {}
            prev_step = {}
            conflicting_records = []

            for ep_key, rec in ranked:
                c1, o1, end1, c2, o2, end2 = ep_key
                (
                    _,
                    _,
                    _,
                    gap,
                    u_k,
                    w_k,
                    t1_k,
                    t2_k,
                    up_k,
                    dn_k,
                    up_nodes_k,
                    dn_nodes_k,
                    b_nodes_k,
                    fb_k,
                    fa_k
                ) = rec["best"]
                if gap < 0:
                    jtype = "terminal_overlap"
                    gap_cnt = -gap
                elif gap == 0:
                    jtype = "direct_abutment"
                    gap_cnt = 0
                else:
                    jtype = "gapped_bridge"
                    gap_cnt = gap

                e1 = (c1, end1)
                e2 = (c2, end2)
                is_primary = (e1 not in used_ends and e2 not in used_ends)
                status = "PRIMARY" if is_primary else "CONFLICTING_ALT"

                # Assign canonical scaffold_event_id for PRIMARY joins
                canon_locus_fwd = (u_k, w_k, b_nodes_k)
                canon_locus_rev = (w_k, u_k, tuple(reversed(b_nodes_k)))
                canon_locus = min(canon_locus_fwd, canon_locus_rev)
                if is_primary:
                    if canon_locus not in locus_to_event_id:
                        locus_to_event_id[canon_locus] = next_event_id
                        next_event_id += 1
                    ev_id = locus_to_event_id[canon_locus]
                    used_ends.add(e1)
                    used_ends.add(e2)
                    next_step[(c1, o1)] = (c2, o2, jtype, ev_id)
                    prev_step[(c2, o2)] = (c1, o1, jtype, ev_id)
                    next_step[(c2, flip_orient(o2))] = (c1, flip_orient(o1), jtype, ev_id)
                    prev_step[(c1, flip_orient(o1))] = (c2, flip_orient(o2), jtype, ev_id)

                    # Tag graph nodes and edges for this primary scaffold join
                    add_node_event_id(u_k, "scaffold_event_id", ev_id)
                    add_node_event_id(w_k, "scaffold_event_id", ev_id)
                    if jtype == "direct_abutment":
                        tag_scaffold_edge(u_k, w_k, target_g, ev_id)
                    elif jtype == "gapped_bridge":
                        for bn in b_nodes_k:
                            if bn in self.pg_graph.nodes:
                                self.pg_graph.nodes[bn]["is_scaffold_path"] = True
                                add_node_event_id(bn, "scaffold_event_id", ev_id)
                        full_seq = [u_k] + list(b_nodes_k) + [w_k]
                        for idx_e in range(len(full_seq) - 1):
                            tag_scaffold_edge(full_seq[idx_e], full_seq[idx_e + 1], target_g, ev_id)
                    elif jtype == "terminal_overlap":
                        for ov_n in b_nodes_k:
                            if ov_n in self.pg_graph.nodes:
                                self.pg_graph.nodes[ov_n]["is_scaffold_path"] = True
                                add_node_event_id(ov_n, "scaffold_event_id", ev_id)
                        ov_seq = ([fb_k] if fb_k is not None else []) + list(b_nodes_k) + ([fa_k] if fa_k is not None else [])
                        for idx_e in range(len(ov_seq) - 1):
                            tag_scaffold_edge(ov_seq[idx_e], ov_seq[idx_e + 1], target_g, ev_id)
                else:
                    ev_id = locus_to_event_id.get(canon_locus, 0)
                    conflicting_records.append((c1, o1, end1, c2, o2, end2, jtype, sorted(rec["refs"])))

                ref_list = sorted(rec["refs"])
                self.inline_scaffold_joins.append({
                    "event_id": ev_id,
                    "status": status,
                    "target_genome": target_g,
                    "contig_1": c1,
                    "orient_1": o1,
                    "end_1": end1,
                    "tip_1": t1_k,
                    "contig_2": c2,
                    "orient_2": o2,
                    "end_2": end2,
                    "tip_2": t2_k,
                    "join_type": jtype,
                    "gap_nodes_count": gap_cnt,
                    "u_node": u_k,
                    "u_family": get_node_fam(u_k),
                    "w_node": w_k,
                    "w_family": get_node_fam(w_k),
                    "up_packet_len": up_k,
                    "down_packet_len": dn_k,
                    "up_packet_families": [get_node_fam(n) for n in up_nodes_k],
                    "down_packet_families": [get_node_fam(n) for n in dn_nodes_k],
                    "bridge_families": [get_node_fam(n) for n in b_nodes_k],
                    "ref_genomes": ref_list,
                    "support_weight": len(ref_list) / num_genomes
                })

            # Chain PRIMARY joins into ordered Superscaffolds (linear and circular)
            visited_contigs = set()
            raw_scaffolds = []
            for cid in t_contigs:
                if cid in visited_contigs:
                    continue
                for start_o in ["+", "-"]:
                    if (cid, start_o) in next_step and (cid, start_o) not in prev_step:
                        chain = []
                        curr = (cid, start_o)
                        while curr:
                            c_id, c_o = curr
                            visited_contigs.add(c_id)
                            chain.append((c_id, c_o))
                            if curr in next_step:
                                nxt_c, nxt_o, _, _ = next_step[curr]
                                if nxt_c in visited_contigs:
                                    break
                                curr = (nxt_c, nxt_o)
                            else:
                                curr = None
                        plus_genes = sum(len(t_contigs[c]) for c, o in chain if o == "+")
                        minus_genes = sum(len(t_contigs[c]) for c, o in chain if o == "-")
                        if minus_genes > plus_genes:
                            chain = [(c, flip_orient(o)) for c, o in reversed(chain)]
                        raw_scaffolds.append(("linear", chain))
                        break

            for cid in t_contigs:
                if cid in visited_contigs:
                    continue
                if (cid, "+") in next_step:
                    chain = []
                    curr = (cid, "+")
                    while curr:
                        c_id, c_o = curr
                        visited_contigs.add(c_id)
                        chain.append((c_id, c_o))
                        if curr in next_step:
                            nxt_c, nxt_o, _, _ = next_step[curr]
                            if nxt_c in visited_contigs:
                                break
                            curr = (nxt_c, nxt_o)
                        else:
                            break
                    plus_genes = sum(len(t_contigs[c]) for c, o in chain if o == "+")
                    minus_genes = sum(len(t_contigs[c]) for c, o in chain if o == "-")
                    if minus_genes > plus_genes:
                        chain = [(c, flip_orient(o)) for c, o in reversed(chain)]
                    raw_scaffolds.append(("circular", chain))

            formatted_scaffolds = []
            placed_contigs = set()
            for topo, chain in raw_scaffolds:
                chain_items = []
                for idx_c, (c_id, c_o) in enumerate(chain):
                    placed_contigs.add(c_id)
                    left_bp, right_bp, len_bp = contig_bp_bounds[target_g][c_id]
                    if idx_c < len(chain) - 1 and (c_id, c_o) in next_step:
                        nxt_jtype = next_step[(c_id, c_o)][2]
                    elif topo == "circular" and idx_c == len(chain) - 1 and (c_id, c_o) in next_step:
                        nxt_jtype = next_step[(c_id, c_o)][2] + "(circular_close)"
                    else:
                        nxt_jtype = "END"
                    chain_items.append({
                        "contig": c_id,
                        "orient": c_o,
                        "left_end": left_bp,
                        "right_end": right_bp,
                        "bp_length": len_bp,
                        "next_join_type": nxt_jtype
                    })
                formatted_scaffolds.append({
                    "topology": topo,
                    "chain": chain_items
                })

            formatted_conflicts = []
            for c1, o1, end1, c2, o2, end2, jtype, refs in conflicting_records:
                left_bp, right_bp, _ = contig_bp_bounds[target_g][c1]
                formatted_conflicts.append({
                    "contig": c1,
                    "orient": o1,
                    "left_end": left_bp,
                    "right_end": right_bp,
                    "details": f"Alt {jtype} {c1}({o1},{end1})->{c2}({o2},{end2}) supported by {','.join(refs)}"
                })

            formatted_unplaced = []
            for cid in t_contigs:
                if cid not in placed_contigs:
                    left_bp, right_bp, len_bp = contig_bp_bounds[target_g][cid]
                    formatted_unplaced.append({
                        "contig": cid,
                        "left_end": left_bp,
                        "right_end": right_bp,
                        "bp_length": len_bp
                    })

            self.genome_superscaffolds[target_g] = {
                "scaffolds": formatted_scaffolds,
                "conflicting": formatted_conflicts,
                "unplaced": formatted_unplaced
            }

        logging.warning(
            f"In-Line Contig Scaffolding: Identified {len(locus_to_event_id)} primary scaffold loci "
            f"({sum(1 for j in self.inline_scaffold_joins if j['status'] == 'PRIMARY')} primary contig joins)."
        )
        return len(locus_to_event_id)

    def export_mauve_alignment_json(self, output_path, max_anchor_gap=15, max_gene_gap=60):
        """
        Directly emits a BV-BRC Mauve-Viewer compatible whole-genome alignment file (`_alignment.json`)
        from the Panaconda pan-synteny graph:
          1. Extracts coalesced single-copy anchor LCBs across contigs, breaking cleanly at contig ends and inversions.
          2. Orders and orients each genome's contigs using Panaconda's non-inverted synteny backbone anchors
             against the consensus most-complete reference genome (with superscaffold fallback for unanchored contigs).
          3. Seriates genome tracks vertically (lcb_idx = 1..K) to minimize inter-track LCB edge crossings.
          4. Attaches `_contig_layout` and local contig coordinates so `GenomeAlignment.js` can align both
             LCB ribbons and zoomed-in gene features / contig boundaries with zero coordinate drift.
        """
        if not hasattr(self, "genome_superscaffolds"):
            self.detect_inline_scaffolds()

        def flip_strand(s):
            return "-" if s == "+" else "+"

        # 1. Precompute feature walks, nucleotide spans, and single-copy anchor occurrences
        contig_feats = {}
        contig_max_bp = {}
        node_genome_counts = collections.defaultdict(lambda: collections.defaultdict(int))

        for g_id, contigs in self.replicon_map.items():
            for c_id, feat_arr in contigs.items():
                f_list = []
                max_bp = 0
                for f_id in feat_arr:
                    f_obj = self.feature_index[f_id]
                    s_bp = min(int(f_obj.start), int(f_obj.end)) if (f_obj.start is not None and f_obj.end is not None) else 1
                    e_bp = max(int(f_obj.start), int(f_obj.end)) if (f_obj.start is not None and f_obj.end is not None) else 1000
                    if e_bp > max_bp:
                        max_bp = e_bp
                    f_strand = str(f_obj.strand) if f_obj.strand in ("+", "-") else "+"
                    nid = f_obj.pg_assignment
                    f_list.append((f_id, nid, s_bp, e_bp, f_strand))
                    if nid is not None and nid in self.pg_graph.nodes:
                        node_genome_counts[nid][g_id] += 1
                contig_feats[(g_id, c_id)] = f_list
                contig_max_bp[(g_id, c_id)] = max(1, max_bp if max_bp > 0 else len(feat_arr) * 1000)

        is_anchor = {
            nid for nid, gcounts in node_genome_counts.items()
            if len(gcounts) >= 2 and all(cnt == 1 for cnt in gcounts.values())
        }

        contig_anchors = {}
        anchor_occ = collections.defaultdict(dict)
        for (g_id, c_id), f_list in contig_feats.items():
            aseq = []
            for f_pos, (f_id, nid, s_bp, e_bp, f_strand) in enumerate(f_list):
                if nid in is_anchor:
                    a_idx = len(aseq)
                    aseq.append((a_idx, f_pos, nid, s_bp, e_bp, f_strand))
                    anchor_occ[nid][g_id] = (c_id, a_idx, f_pos, s_bp, e_bp, f_strand)
            contig_anchors[(g_id, c_id)] = aseq

        all_genomes = list(self.replicon_map.keys())
        if len(all_genomes) < 2:
            with open(output_path, "w") as fh:
                json.dump([], fh)
            return []

        # 2. Choose Consensus Reference Genome:
        #    Prefer fewest contigs with anchors, then fewest cross-genome intra-contig step-direction discordances
        #    (so a consensus non-inverted chromosome is preferred over a strain carrying a large inversion),
        #    then most anchors and largest total nucleotide span.
        genome_discordance = collections.defaultdict(int)
        for g1 in all_genomes:
            for c1 in self.replicon_map[g1]:
                aseq1 = contig_anchors[(g1, c1)]
                if len(aseq1) < 4:
                    continue
                for g2 in all_genomes:
                    if g2 == g1:
                        continue
                    prev_a2 = {}
                    step_counts = collections.defaultdict(lambda: [0, 0])
                    for _, _, nid, _, _, _ in aseq1:
                        if g2 in anchor_occ[nid]:
                            c2, a2, _, _, _, _ = anchor_occ[nid][g2]
                            if c2 in prev_a2:
                                da2 = a2 - prev_a2[c2]
                                if da2 > 0:
                                    step_counts[c2][0] += 1
                                elif da2 < 0:
                                    step_counts[c2][1] += 1
                            prev_a2[c2] = a2
                    for c2, (pos_steps, neg_steps) in step_counts.items():
                        if pos_steps + neg_steps >= 4:
                            genome_discordance[g1] += min(pos_steps, neg_steps)

        def ref_sort_key(gid):
            c_with_anchors = sum(1 for cid in self.replicon_map[gid] if len(contig_anchors[(gid, cid)]) > 0)
            total_anchors = sum(len(contig_anchors[(gid, cid)]) for cid in self.replicon_map[gid])
            total_bp = sum(contig_max_bp[(gid, cid)] for cid in self.replicon_map[gid])
            return (
                c_with_anchors if c_with_anchors > 0 else 999999,
                genome_discordance[gid],
                -total_anchors,
                -total_bp,
                gid
            )

        ref_gid = min(all_genomes, key=ref_sort_key)

        # 3. Extract Coalesced Collinear Anchor LCBs
        seed_contigs = []
        for cid in sorted(self.replicon_map[ref_gid].keys(), key=lambda c: (-contig_max_bp[(ref_gid, c)], c)):
            seed_contigs.append((ref_gid, cid))
        other_contigs = [
            (gid, cid)
            for gid in all_genomes if gid != ref_gid
            for cid in self.replicon_map[gid]
        ]
        other_contigs.sort(key=lambda gc: (-len(contig_anchors[gc]), gc[0], gc[1]))
        seed_contigs.extend(other_contigs)

        visited_anchors = set()
        raw_lcbs = []

        for seed_g, seed_c in seed_contigs:
            aseq = contig_anchors[(seed_g, seed_c)]
            i = 0
            while i < len(aseq):
                _, seed_fpos, seed_nid, _, _, _ = aseq[i]
                if seed_nid in visited_anchors:
                    i += 1
                    continue
                active_g = set(anchor_occ[seed_nid].keys())
                if len(active_g) < 2:
                    visited_anchors.add(seed_nid)
                    i += 1
                    continue

                chain_nids = [seed_nid]
                visited_anchors.add(seed_nid)
                dir_map = {g: (1 if g == seed_g else 0) for g in active_g}
                curr_i = i

                while True:
                    # Stop if the current anchor already sits at a physical contig boundary in any active genome
                    at_contig_end = False
                    if len(chain_nids) >= 2:
                        last_nid = chain_nids[-1]
                        for g in active_g:
                            cg, ag_idx, _, _, _, _ = anchor_occ[last_nid][g]
                            g_aseq_len = len(contig_anchors[(g, cg)])
                            if (dir_map[g] == 1 and ag_idx == g_aseq_len - 1) or (dir_map[g] == -1 and ag_idx == 0):
                                at_contig_end = True
                                break
                    if at_contig_end:
                        break

                    curr_nid = chain_nids[-1]
                    _, curr_fpos, _, _, _, _ = aseq[curr_i]
                    found_next = False

                    for cand_i in range(curr_i + 1, min(len(aseq), curr_i + max_anchor_gap + 1)):
                        _, cand_fpos, cand_nid, _, _, _ = aseq[cand_i]
                        if cand_nid in visited_anchors:
                            continue
                        if cand_fpos - curr_fpos > max_gene_gap:
                            break
                        if set(anchor_occ[cand_nid].keys()) != active_g:
                            continue

                        step_ok = True
                        proposed_dirs = {}
                        for g in active_g:
                            if g == seed_g:
                                proposed_dirs[g] = 1
                                continue
                            cg_curr, ag_curr, fg_curr, _, _, _ = anchor_occ[curr_nid][g]
                            cg_cand, ag_cand, fg_cand, _, _, _ = anchor_occ[cand_nid][g]
                            if cg_curr != cg_cand:
                                step_ok = False
                                break
                            da = ag_cand - ag_curr
                            df = fg_cand - fg_curr
                            if da == 0 or abs(da) > max_anchor_gap or abs(df) > max_gene_gap:
                                step_ok = False
                                break
                            sdir = 1 if da > 0 else -1
                            if dir_map[g] != 0 and dir_map[g] != sdir:
                                step_ok = False
                                break
                            proposed_dirs[g] = sdir

                        if step_ok:
                            # Mark any skipped intermediate anchors inside this collinear step as visited
                            # so they do not spawn nested micro-LCBs when scanning subsequent seed genomes
                            for skip_i in range(curr_i + 1, cand_i):
                                visited_anchors.add(aseq[skip_i][2])
                            for g in active_g:
                                cg_curr, ag_curr, _, _, _, _ = anchor_occ[curr_nid][g]
                                _, ag_cand, _, _, _, _ = anchor_occ[cand_nid][g]
                                g_aseq = contig_anchors[(g, cg_curr)]
                                lo_a, hi_a = min(ag_curr, ag_cand), max(ag_curr, ag_cand)
                                for mid_a in range(lo_a + 1, hi_a):
                                    visited_anchors.add(g_aseq[mid_a][2])

                            chain_nids.append(cand_nid)
                            visited_anchors.add(cand_nid)
                            for g, sdir in proposed_dirs.items():
                                dir_map[g] = sdir
                            curr_i = cand_i
                            found_next = True
                            break

                    if not found_next:
                        break

                if len(chain_nids) >= 2 or (len(aseq) <= 2 and len(chain_nids) == 1):
                    # Determine each genome's raw LCB span and strand relative to reference/seed genome
                    base_g = ref_gid if ref_gid in active_g else seed_g
                    base_dir = dir_map.get(base_g, 1) or 1
                    base_first_strand = anchor_occ[chain_nids[0]][base_g][5]

                    occ_map = {}
                    max_span_bp = 0
                    for g in active_g:
                        cg = anchor_occ[chain_nids[0]][g][0]
                        s_bp = min(anchor_occ[n][g][3] for n in chain_nids)
                        e_bp = max(anchor_occ[n][g][4] for n in chain_nids)
                        if e_bp - s_bp > max_span_bp:
                            max_span_bp = e_bp - s_bp
                        if len(chain_nids) >= 2:
                            g_dir = dir_map.get(g, 1) or 1
                            rel_strand = "+" if g_dir == base_dir else "-"
                        else:
                            g_first_strand = anchor_occ[chain_nids[0]][g][5]
                            rel_strand = "+" if g_first_strand == base_first_strand else "-"
                        occ_map[g] = {
                            "contig": cg,
                            "local_start": s_bp,
                            "local_end": e_bp,
                            "local_strand": rel_strand
                        }

                    non_inv_count = sum(
                        1 for n in chain_nids
                        if not self.pg_graph.nodes[n].get("inverted_block")
                    )
                    raw_lcbs.append({
                        "nids": chain_nids,
                        "weight": len(chain_nids),
                        "non_inv_weight": non_inv_count,
                        "max_span_bp": max_span_bp,
                        "occ": occ_map
                    })
                i = curr_i + 1

        # Filter out noisy 2-anchor micro-LCBs (< 2.5 kb and < 3 anchors) when substantial LCBs exist
        substantial_lcbs = [
            lcb for lcb in raw_lcbs
            if lcb["weight"] >= 3 or lcb["max_span_bp"] >= 2500
        ]
        if len(substantial_lcbs) >= 5:
            raw_lcbs = substantial_lcbs

        # Filter to genomes that participate in at least one LCB
        active_genomes_set = set()
        for lcb in raw_lcbs:
            if len(lcb["occ"]) >= 2:
                active_genomes_set.update(lcb["occ"].keys())

        if len(active_genomes_set) < 2 or not raw_lcbs:
            with open(output_path, "w") as fh:
                json.dump([], fh)
            return []

        if ref_gid not in active_genomes_set:
            ref_gid = min(active_genomes_set, key=ref_sort_key)

        # 4. Compute Optimal Contig Order & Orientation per Genome
        contig_layout = OrderedDict()
        contig_offsets = {}

        # 4a. Reference genome contigs: ordered by decreasing nucleotide length (+ strand)
        ref_contigs_sorted = sorted(
            self.replicon_map[ref_gid].keys(),
            key=lambda cid: (-contig_max_bp[(ref_gid, cid)], cid)
        )
        contig_layout[ref_gid] = []
        contig_offsets[ref_gid] = {}
        cur_off = 0
        for cid in ref_contigs_sorted:
            clen = contig_max_bp[(ref_gid, cid)]
            contig_layout[ref_gid].append({
                "sequence_id": cid,
                "strand": "+",
                "bp_length": clen
            })
            contig_offsets[ref_gid][cid] = (cur_off, "+", clen)
            cur_off += clen

        # Helper to compute global coordinate on ref_gid
        def get_ref_mid(lcb):
            rocc = lcb["occ"][ref_gid]
            rcid = rocc["contig"]
            roff, _, _ = contig_offsets[ref_gid][rcid]
            return roff + 0.5 * (rocc["local_start"] + rocc["local_end"])

        # 4b. Non-reference genomes: orient & order contigs directly by non-inverted synteny with ref_gid
        #     (using superscaffold adjacency only as a fallback for contigs without direct ref_gid LCB hits)
        for gid in all_genomes:
            if gid == ref_gid or gid not in active_genomes_set:
                continue

            contig_votes = {}
            for cid in self.replicon_map[gid]:
                contig_votes[cid] = {
                    "plus_non_inv": 0,
                    "minus_non_inv": 0,
                    "plus_all": 0,
                    "minus_all": 0,
                    "ref_pts": []
                }

            for lcb in raw_lcbs:
                if ref_gid in lcb["occ"] and gid in lcb["occ"]:
                    gocc = lcb["occ"][gid]
                    cid = gocc["contig"]
                    w_all = lcb["weight"]
                    w_ni = lcb["non_inv_weight"]
                    r_mid = get_ref_mid(lcb)
                    l_mid = 0.5 * (gocc["local_start"] + gocc["local_end"])
                    if gocc["local_strand"] == "+":
                        contig_votes[cid]["plus_all"] += w_all
                        contig_votes[cid]["plus_non_inv"] += w_ni
                    else:
                        contig_votes[cid]["minus_all"] += w_all
                        contig_votes[cid]["minus_non_inv"] += w_ni
                    contig_votes[cid]["ref_pts"].append((r_mid, l_mid, w_all, w_ni, gocc["local_strand"]))

            best_contig_orient = {}
            contig_target_ref_pos = {}
            for cid, vinfo in contig_votes.items():
                has_ni = (vinfo["plus_non_inv"] + vinfo["minus_non_inv"]) > 0
                if has_ni:
                    best_contig_orient[cid] = "+" if vinfo["plus_non_inv"] >= vinfo["minus_non_inv"] else "-"
                elif (vinfo["plus_all"] + vinfo["minus_all"]) > 0:
                    best_contig_orient[cid] = "+" if vinfo["plus_all"] >= vinfo["minus_all"] else "-"
                else:
                    best_contig_orient[cid] = "+"

                if vinfo["ref_pts"]:
                    # Weighted mean reference coordinate using non-inverted LCB weights when available
                    tot_w = sum((x[3] if has_ni else x[2]) for x in vinfo["ref_pts"])
                    if tot_w > 0:
                        mean_r = sum(x[0] * (x[3] if has_ni else x[2]) for x in vinfo["ref_pts"]) / float(tot_w)
                    else:
                        mean_r = sum(x[0] for x in vinfo["ref_pts"]) / float(len(vinfo["ref_pts"]))
                    contig_target_ref_pos[cid] = mean_r
                else:
                    contig_target_ref_pos[cid] = None

            # Fallback propagation along Panaconda superscaffolds ONLY for contigs lacking direct ref_gid LCBs
            scaf_data = getattr(self, "genome_superscaffolds", {}).get(gid, {})
            for scaf in scaf_data.get("scaffolds", []):
                chain = [item for item in scaf.get("chain", []) if item["contig"] in self.replicon_map[gid]]
                if len(chain) < 2:
                    continue
                for idx_c, item in enumerate(chain):
                    cid = item["contig"]
                    if contig_target_ref_pos[cid] is not None:
                        continue
                    # Find nearest neighbor in the same superscaffold chain that has a known ref position
                    for dist in range(1, len(chain)):
                        for nbr_idx in (idx_c - dist, idx_c + dist):
                            if 0 <= nbr_idx < len(chain):
                                nbr_cid = chain[nbr_idx]["contig"]
                                if contig_target_ref_pos[nbr_cid] is not None:
                                    same_chain_orient = (item["orient"] == chain[nbr_idx]["orient"])
                                    best_contig_orient[cid] = (
                                        best_contig_orient[nbr_cid]
                                        if same_chain_orient
                                        else flip_strand(best_contig_orient[nbr_cid])
                                    )
                                    offset_dir = 1 if nbr_idx < idx_c else -1
                                    if best_contig_orient[nbr_cid] == "-":
                                        offset_dir = -offset_dir
                                    contig_target_ref_pos[cid] = contig_target_ref_pos[nbr_cid] + offset_dir * 0.1 * dist
                                    break
                        if contig_target_ref_pos[cid] is not None:
                            break

            sorted_cids = sorted(
                self.replicon_map[gid].keys(),
                key=lambda cid: (
                    0 if contig_target_ref_pos[cid] is not None else 1,
                    contig_target_ref_pos[cid] if contig_target_ref_pos[cid] is not None else float("inf"),
                    -contig_max_bp[(gid, cid)],
                    cid
                )
            )

            contig_layout[gid] = []
            contig_offsets[gid] = {}
            cur_off = 0
            for cid in sorted_cids:
                c_orient = best_contig_orient[cid]
                clen = contig_max_bp[(gid, cid)]
                contig_layout[gid].append({
                    "sequence_id": cid,
                    "strand": c_orient,
                    "bp_length": clen
                })
                contig_offsets[gid][cid] = (cur_off, c_orient, clen)
                cur_off += clen

        # 5. Compute Global Coordinates per (LCB, Genome) and Seriate Genome Tracks Vertically
        lcb_global_coords = []
        for lcb in raw_lcbs:
            g_coords = {}
            for gid, gocc in lcb["occ"].items():
                if gid not in contig_offsets:
                    continue
                cid = gocc["contig"]
                c_off, c_orient, c_len = contig_offsets[gid][cid]
                raw_s = gocc["local_start"]
                raw_e = gocc["local_end"]
                raw_str = gocc["local_strand"]
                if c_orient == "+":
                    g_s = c_off + raw_s
                    g_e = c_off + raw_e
                    g_str = raw_str
                else:
                    g_s = c_off + max(1, c_len - raw_e + 1)
                    g_e = c_off + max(1, c_len - raw_s + 1)
                    g_str = flip_strand(raw_str)
                g_coords[gid] = {
                    "start": int(g_s),
                    "end": int(g_e),
                    "mid": 0.5 * (g_s + g_e),
                    "strand": g_str,
                    "contig": cid,
                    "contig_orient": c_orient,
                    "local_start": int(raw_s),
                    "local_end": int(raw_e),
                    "local_strand": raw_str
                }
            if len(g_coords) >= 2:
                # Normalize strands within each LCB so the reference/topmost genome is '+'
                lcb_global_coords.append(g_coords)

        active_genomes = [g for g in all_genomes if g in contig_offsets]
        pair_crossings = collections.defaultdict(int)
        for i_g in range(len(active_genomes)):
            g1 = active_genomes[i_g]
            for j_g in range(i_g + 1, len(active_genomes)):
                g2 = active_genomes[j_g]
                shared_pts = [
                    (gc[g1]["mid"], gc[g2]["mid"])
                    for gc in lcb_global_coords
                    if g1 in gc and g2 in gc
                ]
                shared_pts.sort(key=lambda x: x[0])
                # Count inversions in y
                y_vals = [pt[1] for pt in shared_pts]
                cross_cnt = 0
                for idx1 in range(len(y_vals)):
                    y1 = y_vals[idx1]
                    for idx2 in range(idx1 + 1, len(y_vals)):
                        if y1 > y_vals[idx2]:
                            cross_cnt += 1
                pair_crossings[(g1, g2)] = cross_cnt
                pair_crossings[(g2, g1)] = cross_cnt

        if len(active_genomes) <= 8:
            import itertools
            best_order = [ref_gid] + [g for g in active_genomes if g != ref_gid]
            best_cost = sum(pair_crossings[(best_order[k], best_order[k + 1])] for k in range(len(best_order) - 1))
            for perm in itertools.permutations(active_genomes):
                cand = list(perm)
                cost = sum(pair_crossings[(cand[k], cand[k + 1])] for k in range(len(cand) - 1))
                if cost < best_cost or (cost == best_cost and cand.index(ref_gid) < best_order.index(ref_gid)):
                    best_cost = cost
                    best_order = cand
            track_order = best_order
        else:
            # Greedy nearest-neighbor + 2-opt local search
            other_active = [g for g in active_genomes if g != ref_gid]
            rem = set(other_active)
            track_order = [ref_gid]
            while rem:
                last_g = track_order[-1]
                nxt_g = min(rem, key=lambda g: (pair_crossings[(last_g, g)], g))
                track_order.append(nxt_g)
                rem.remove(nxt_g)
            improved = True
            while improved:
                improved = False
                for i_idx in range(len(track_order) - 1):
                    for j_idx in range(i_idx + 1, len(track_order)):
                        cand = track_order[:i_idx] + list(reversed(track_order[i_idx:j_idx + 1])) + track_order[j_idx + 1:]
                        cur_c = sum(pair_crossings[(track_order[k], track_order[k + 1])] for k in range(len(track_order) - 1))
                        new_c = sum(pair_crossings[(cand[k], cand[k + 1])] for k in range(len(cand) - 1))
                        if new_c < cur_c:
                            track_order = cand
                            improved = True

        track_idx_map = {gid: idx + 1 for idx, gid in enumerate(track_order)}

        # 6. Format Output LCB Array for MauveViewer & GenomeAlignment.js
        def lcb_sort_key(gc):
            min_t = min(track_idx_map[g] for g in gc)
            top_g = track_order[min_t - 1]
            return (min_t, gc[top_g]["start"], -len(gc))

        lcb_global_coords.sort(key=lcb_sort_key)

        formatted_lcbs = []
        for gc in lcb_global_coords:
            sorted_gids = sorted(gc.keys(), key=lambda g: track_idx_map[g])
            top_g = sorted_gids[0]
            flip_all = (gc[top_g]["strand"] == "-")
            lcb_regions = []
            for gid in sorted_gids:
                info = gc[gid]
                disp_strand = flip_strand(info["strand"]) if flip_all else info["strand"]
                raw_strand = flip_strand(info["local_strand"]) if flip_all else info["local_strand"]
                lcb_regions.append({
                    "name": f"{gid}.fasta",
                    "start": info["start"],
                    "end": info["end"],
                    "strand": disp_strand,
                    "lcb_idx": track_idx_map[gid],
                    "contig": info["contig"],
                    "contig_orient": info["contig_orient"],
                    "local_start": info["local_start"],
                    "local_end": info["local_end"],
                    "local_strand": raw_strand
                })
            formatted_lcbs.append(lcb_regions)

        if formatted_lcbs and formatted_lcbs[0]:
            ordered_layout_meta = OrderedDict()
            for gid in track_order:
                ordered_layout_meta[gid] = contig_layout[gid]
            formatted_lcbs[0][0]["_contig_layout"] = ordered_layout_meta
            formatted_lcbs[0][0]["_track_order"] = track_order

        with open(output_path, "w") as fh:
            json.dump(formatted_lcbs, fh, indent=2)

        total_crossings = sum(pair_crossings[(track_order[k], track_order[k + 1])] for k in range(len(track_order) - 1))
        logging.warning(
            f"Mauve Alignment Export: Emitted {len(formatted_lcbs)} coalesced LCBs across {len(track_order)} genomes "
            f"to {output_path} (total adjacent-track LCB crossings: {total_crossings})."
        )
        return formatted_lcbs

    def compute_graph_metrics(self):
        """
        Calculates node metrics (length, diversity, labels, CNV clusters, and Macro-Conflicts).
        Leaves all features and edges as fast Python dicts and sets.
        """
        num_genomes = float(len(self.replicon_map.keys()))
        alt_group = {}
        processed_n = set([])
        grp_id = 1
        
        # 1. Build alt_groups mapping from identical k-mer neighborhood repeats (rf_node columns) and local shift alternates (pg_node_alt)
        for rf_node in self.rf_node_index:
            col_fam_pgs = collections.defaultdict(set)
            for rhs_f in rf_node.features[0] | rf_node.assigned_features[0]:
                for offset in range(self.ksize):
                    f_id = rhs_f - offset
                    col = (self.ksize - 1) - offset
                    feat = self.feature_index[f_id]
                    if feat.pg_assignment is not None and feat.group_id:
                        col_fam_pgs[(col, feat.group_id)].add(feat.pg_assignment)
            for rhs_f in rf_node.features[1] | rf_node.assigned_features[1]:
                for offset in range(self.ksize):
                    f_id = rhs_f - offset
                    col = offset
                    feat = self.feature_index[f_id]
                    if feat.pg_assignment is not None and feat.group_id:
                        col_fam_pgs[(col, feat.group_id)].add(feat.pg_assignment)
            for pgs in col_fam_pgs.values():
                if len(pgs) > 1:
                    self.storeAlternates(pgs)

        for n, alts in self.pg_node_alt.items():
            if n in processed_n:
                continue
            else:
                processed_n.update(alts)
                for alt in alts:
                    alt_group[alt] = grp_id
                grp_id += 1
                
        # 2. Macro-Node (CNV Cluster) Conflict Detection (Local Tandem vs. Fragmented Localized vs. Remote CNV Clusters)
        clusters = {}
        for node, c_id in alt_group.items():
            clusters.setdefault(c_id, []).append(node)

        undir_nbrs = {
            u: (set(self.pg_graph.predecessors(u)) | set(self.pg_graph.successors(u)))
            for u in self.pg_graph.nodes()
        }

        macro_conflicts = set()
        repeat_ambig_nodes = set()
        remote_cnv_nodes = set()

        for c_id, nodes in clusters.items():
            cluster_genomes = {}
            cluster_gen_copies = collections.defaultdict(int)
            for node in nodes:
                feat_dict = self.pg_graph.nodes[node].get("features", {})
                for gen_id, seq_dict in feat_dict.items():
                    if gen_id in ["info", "md5", "start", "end"]:
                        continue
                    cluster_genomes.setdefault(gen_id, set()).update(seq_dict.keys())
                    for f_list in seq_dict.values():
                        cluster_gen_copies[gen_id] += len(f_list)

            if not any(copies > 1 for copies in cluster_gen_copies.values()):
                continue

            # Partition cluster nodes into spatially localized graph sub-components (distance <= 4 hops in pg_graph)
            parent = {u: u for u in nodes}
            def find_sc(x):
                while parent[x] != x:
                    parent[x] = parent[parent[x]]
                    x = parent[x]
                return x
            node_set = set(nodes)
            for u in nodes:
                q = collections.deque([(u, 0)])
                seen = {u: 0}
                while q:
                    curr, dist = q.popleft()
                    if dist >= 4:
                        continue
                    for nb in undir_nbrs.get(curr, set()):
                        if nb not in seen:
                            seen[nb] = dist + 1
                            if nb in node_set:
                                ru, rv = find_sc(u), find_sc(nb)
                                if ru != rv:
                                    parent[ru] = rv
                            q.append((nb, dist + 1))

            subcomps = collections.defaultdict(list)
            for u in nodes:
                subcomps[find_sc(u)].append(u)

            genome_subcomps = collections.defaultdict(set)
            for sc_id, sc_nodes in subcomps.items():
                sc_genomes = {}
                sc_gen_copies = collections.defaultdict(int)
                for node in sc_nodes:
                    feat_dict = self.pg_graph.nodes[node].get("features", {})
                    for gen_id, seq_dict in feat_dict.items():
                        if gen_id in ["info", "md5", "start", "end"]:
                            continue
                        genome_subcomps[gen_id].add(sc_id)
                        sc_genomes.setdefault(gen_id, set()).update(seq_dict.keys())
                        for f_list in seq_dict.values():
                            sc_gen_copies[gen_id] += len(f_list)

                if any(copies > 1 for copies in sc_gen_copies.values()):
                    repeat_ambig_nodes.update(sc_nodes)
                if (
                    any(len(contigs) > 1 for contigs in sc_genomes.values())
                    and any(len(contigs) == 1 for contigs in sc_genomes.values())
                ):
                    macro_conflicts.update(sc_nodes)

            if len(subcomps) > 1 and any(len(sc_set) > 1 for sc_set in genome_subcomps.values()):
                remote_cnv_nodes.update(nodes)

        # 3. Compute Node Metrics
        for n, d in self.pg_graph.nodes(data=True):
            label_set = set([])
            cur_diversity = {}

            first_group = next(i for key, i in d["features"].items() if type(i) == dict and key != "info")
            f_id = next(iter(first_group.values()))[0]
            d["label"] = self.feature_index[f_id].group_id
            d["family"] = d["label"]
            
            total_len = 0
            feat_count = 0
            for g_id, c_dict in d["features"].items():
                if g_id in ["info", "md5", "start", "end"]: continue
                for c_id, f_list in c_dict.items():
                    for f_idx in f_list:
                        f_obj = self.feature_index[f_idx]
                        total_len += abs(int(f_obj.end) - int(f_obj.start)) + 1
                        feat_count += 1
            
            d["length"] = int(total_len / feat_count) if feat_count > 0 else 1000

            for g in d["features"]:
                if g in ["md5", "start", "end", "info"]: continue
                
                f_id = next(iter(d["features"][g].values()))[0]
                self.trackDiversity(f_id, cur_diversity)
                for s in d["features"][g]:
                    feature_refs = []
                    for f in d["features"][g][s]:
                        feature_refs.append(self.feature_index[f].feature_ref)
                        if self.label_function:
                            label_set.add(self.feature_index[f].function)
                    
            d["diversity"] = self.calcDiversity(cur_diversity)            
            if self.label_function and label_set:
                d["label"] = list(label_set)[0]
                
            if n in repeat_ambig_nodes:
                d["repeat_ambiguity"] = True
            if n in macro_conflicts:
                d["repeat_ambiguity_fragmentation"] = True
            if n in remote_cnv_nodes:
                d["remote_cnv"] = True
                
            d["cnv_cluster_id"] = alt_group.get(n, 0)
            
        # 4. Compute Edge Weights (Leave them as sets!)
        total_contigs = float(sum(len(c) for c in self.replicon_map.values()))
        
        for u, v, attr in self.pg_graph.edges(data=True):
            if self.context == "contig" and "sequences" in attr:
                attr["weight"] = len(attr["sequences"]) / total_contigs if total_contigs > 0 else 0.0
            elif "genomes" in attr:
                attr["weight"] = len(attr["genomes"]) / num_genomes if num_genomes > 0 else 0.0

    def serialize_graph_for_gexf(self, target_graph=None):
            """
            Translates internal feature integers to external string references,
            and converts sets/dicts into JSON/CSV strings for GEXF XML export.
            MUST run after all graph analytics and GFA exports are complete.
            """
            if target_graph is None:
                target_graph = self.pg_graph
                
            for n, d in target_graph.nodes(data=True):
                if "features" in d and not isinstance(d["features"], str):
                    formatted_features = {}
                    for g_id, c_dict in d["features"].items():
                        if g_id in ["info", "md5", "start", "end"]:
                            formatted_features[g_id] = c_dict
                            continue
                        
                        formatted_features[g_id] = {}
                        for c_id, f_list in c_dict.items():
                            # Translate internal integer ID to external string reference
                            formatted_features[g_id][c_id] = [self.feature_index[f].feature_ref for f in f_list]
                            
                    d["features"] = json.dumps(formatted_features)
                
                for key, val in list(d.items()):
                    if isinstance(val, set):
                        d[key] = ','.join(map(str, val))
                    
            for u, v, attr in target_graph.edges(data=True):
                for a in list(attr.keys()):
                    if isinstance(attr[a], set):
                        attr[a] = ','.join(map(str, attr[a]))
            
    
    
    def tag_structural_variants(self):
        """
        Analyzes the generated PS-graph to explicitly tag SVs based on the chosen Context.
        Uses "Path Drop-Out" and "Dangling End" rules to precisely identify SVs while
        protecting against fragmented assemblies.
        """
        sv_edges = 0
        rearrangement_junction_pairs = set()
        inv_graph = nx.Graph()
        UG = self.get_undirected_pg_graph()  # Needed for tracing precise CNV detours

        
        # --- NEW: Bring in the Terminal Check Helpers ---
        def is_terminal(feat_id):
            feat = self.feature_index[feat_id]
            contig_array = self.replicon_map[feat.genome_id][feat.contig_id]
            return (contig_array[0] == feat_id) or (contig_array[-1] == feat_id)

        def get_terminal_contigs_in_node(target_genome, pg_node):
            feat_dict = self.pg_graph.nodes[pg_node].get('features', {})
            term_c = set()
            if target_genome in feat_dict:
                for c_id, f_list in feat_dict[target_genome].items():
                    if any(is_terminal(f) for f in f_list):
                        term_c.add(c_id)
            return term_c
        # ------------------------------------------------
        
        def get_edge_genomes(n1, n2):
            if UG.has_edge(n1, n2):
                return set(UG.edges[n1, n2].get('genomes', set()))
            return set()
            
        for u, v, d in self.pg_graph.edges(data=True):
            d["inverted_block"] = False

            u_node = self.pg_graph.nodes[u]
            v_node = self.pg_graph.nodes[v]
            
            # --- REMOVED THE TARGET_CLASSES GATE ---
            # Now we evaluate all edges for drop-outs to catch clean SVs!
            drop_outs = set()
            
            u_feat = self.pg_graph.nodes[u].get('features', {})
            v_feat = self.pg_graph.nodes[v].get('features', {})
            
            u_cnv = self.pg_graph.nodes[u].get('cnv_cluster_id', 0)
            v_cnv = self.pg_graph.nodes[v].get('cnv_cluster_id', 0)
            
            if self.context == "genome":
                u_items = set(u_feat.keys()) - {'info', 'md5', 'start', 'end'}
                v_items = set(v_feat.keys()) - {'info', 'md5', 'start', 'end'}
                
                # Pool bidirectional support to prevent inversions from flagging as dropouts
                edge_items = set(d.get('genomes', set()))
                if self.pg_graph.has_edge(v, u):
                    edge_items.update(self.pg_graph.edges[v, u].get('genomes', set()))
                    
                shared_items = u_items.intersection(v_items)
                drop_outs = shared_items - edge_items
                
            elif self.context == "contig":
                u_items, v_items = set(), set()
                for gen_dict in u_feat.values():
                    if isinstance(gen_dict, dict): u_items.update(gen_dict.keys())
                for gen_dict in v_feat.values():
                    if isinstance(gen_dict, dict): v_items.update(gen_dict.keys())
                    
                edge_items = set(d.get('sequences', set()))
                if self.pg_graph.has_edge(v, u):
                    edge_items.update(self.pg_graph.edges[v, u].get('sequences', set()))
                    
                shared_items = u_items.intersection(v_items)
                drop_outs = shared_items - edge_items
                
            if drop_outs:
                    edge_support = len(edge_items)
                    shared_support = len(shared_items)

                    true_rearrangements = set()
                    cnv_detours = set()
                    assembly_gaps = set()
                    origin_wraps = set()

                    for drop_gen in drop_outs:
                        u_tc = get_terminal_contigs_in_node(drop_gen, u)
                        v_tc = get_terminal_contigs_in_node(drop_gen, v)
                        if u_tc and v_tc:
                            if any(c1 != c2 for c1 in u_tc for c2 in v_tc):
                                assembly_gaps.add(drop_gen)
                            else:
                                origin_wraps.add(drop_gen)

                    # If this edge carries the majority of the shared genomes, it is the Highway.
                    # Do not impugn it as a rearrangement, but still allow it to serve as a 1-hop scaffold bridge!
                    if edge_support > (shared_support / 2.0):
                        if assembly_gaps:
                            d["is_scaffold_path"] = True
                            prev_sc = set(str(d.get("scaffold_entities", "")).split(",")) - {""}
                            d["scaffold_entities"] = ",".join(sorted(prev_sc | assembly_gaps))
                            if "sv_entities" not in d:
                                d["sv_entities"] = ",".join(sorted(assembly_gaps))
                        continue

                    # Track the physical nature of the divergence
                    is_intra_contig = False
                    is_inter_contig = False
                    
                    for drop_gen in drop_outs:
                        if drop_gen in assembly_gaps or drop_gen in origin_wraps:
                            continue
                            
                        # --- PRECISE CNV DETOUR LOGIC ---
                        is_detour = False
                        if u_cnv != 0 and u_cnv == v_cnv:
                            is_detour = True
                        if not is_detour and (u_cnv != 0 or v_cnv != 0):
                            target_cnvs = {c for c in (u_cnv, v_cnv) if c != 0}
                            for neighbor in UG.neighbors(u):
                                if self.pg_graph.nodes[neighbor].get('cnv_cluster_id', 0) in target_cnvs:
                                    if drop_gen in get_edge_genomes(u, neighbor):
                                        is_detour = True; break
                            if not is_detour:
                                for neighbor in UG.neighbors(v):
                                    if self.pg_graph.nodes[neighbor].get('cnv_cluster_id', 0) in target_cnvs:
                                        if drop_gen in get_edge_genomes(v, neighbor):
                                            is_detour = True; break
                        # -------------------------------------
                        
                        if is_detour:
                            cnv_detours.add(drop_gen)
                        else:
                            true_rearrangements.add(drop_gen)
                            # DYNAMIC TOPOLOGY CHECK: Are U and V on the same contig for this genome?
                            u_contigs = set(self.pg_graph.nodes[u]['features'][drop_gen].keys())
                            v_contigs = set(self.pg_graph.nodes[v]['features'][drop_gen].keys())
                            if u_contigs & v_contigs:
                                is_intra_contig = True
                            else:
                                is_inter_contig = True
                            
                    # Apply final tags based on precisely parsed dropouts
                    if true_rearrangements:
                        assigned_jct = False
                        is_sb_edge = bool(
                            d.get("is_superbubble")
                            or (self.pg_graph.has_edge(v, u) and self.pg_graph.edges[v, u].get("is_superbubble"))
                            or u_node.get("is_superbubble")
                            or v_node.get("is_superbubble")
                        )

                        if d.get("alternative_path") or d.get("alt_path_junction") or u_node.get("alternative_path") or v_node.get("alternative_path"):
                            d["alt_path_junction"] = True
                            assigned_jct = True
                        if d.get("translocation_bridge") or d.get("bridge_junction") or u_node.get("translocation_bridge") or v_node.get("translocation_bridge"):
                            d["bridge_junction"] = True
                            assigned_jct = True
                        if u_node.get("synteny_breakpoint") or v_node.get("synteny_breakpoint"):
                            d["breakpoint_junction"] = True
                            assigned_jct = True
                        if is_inter_contig and (u_node.get("repeat_ambiguity_fragmentation") or v_node.get("repeat_ambiguity_fragmentation")):
                            d["repeat_fragmentation_junction"] = True
                            assigned_jct = True
                            
                        is_island_empty_site = (frozenset((u, v)) in getattr(self, "island_anchor_pairs", set()))
                        # Only apply Rearrangement Junction flags when the edge is not already a superbubble, island, bridge, or breakpoint/repeat junction!
                        if not assigned_jct and not is_sb_edge and not is_island_empty_site:
                            if is_inter_contig:
                                d["inter_contig_rearrangement"] = True
                            if is_intra_contig:
                                d["intra_contig_rearrangement"] = True
                            d["sv_entities"] = ",".join(sorted(edge_items))
                            sv_edges += 1
                            rearrangement_junction_pairs.add(frozenset((u, v)))
                        elif assigned_jct:
                            d["sv_entities"] = ",".join(sorted(edge_items))
                    elif cnv_detours:
                        d["repeat_ambiguity_detour"] = True
                        d["sv_entities"] = ",".join(sorted(edge_items))
                    if assembly_gaps:
                        d["is_scaffold_path"] = True
                        prev_sc = set(str(d.get("scaffold_entities", "")).split(",")) - {""}
                        d["scaffold_entities"] = ",".join(sorted(prev_sc | assembly_gaps))
                        if "sv_entities" not in d:
                            d["sv_entities"] = ",".join(sorted(assembly_gaps))

        def has_local_alt_path(src, dst, banned_nodes=None, max_hops=15):
            if src == dst or not UG.has_node(src) or not UG.has_node(dst):
                return False
            q = deque([(src, 0)])
            vis = {src}
            while q:
                cur, dist = q.popleft()
                if cur == dst:
                    return True
                if dist >= max_hops:
                    continue
                for nb in UG.neighbors(cur):
                    if cur == src and nb == dst and banned_nodes is None:
                        continue
                    if banned_nodes and nb in banned_nodes:
                        continue
                    if nb not in vis:
                        vis.add(nb)
                        q.append((nb, dist + 1))
            return False

        # Pass 1: Identify core inverted edges from the polarity-normalized contig walks
        for u, v, d in self.pg_graph.edges(data=True):
            if u == v:
                continue
            # Condition 1: Topological opposite walk direction in polarity-normalized graph
            is_topological_inv = self.pg_graph.has_edge(v, u)
            # Condition 2: Both flanking genes have polarity-normalized strand inversions on a local transition (never across a long-range rearrangement jump)
            both_nodes_inv = bool(self.pg_graph.nodes[u].get("inverted_block") and self.pg_graph.nodes[v].get("inverted_block"))
            is_rearrangement_jump = bool(d.get("intra_contig_rearrangement") or d.get("inter_contig_rearrangement") or d.get("breakpoint_junction"))
            is_local_node_inv = both_nodes_inv and (not is_rearrangement_jump or has_local_alt_path(u, v, max_hops=15))

            if is_topological_inv or is_local_node_inv:
                d["inverted_block"] = True
                inv_graph.add_edge(u, v)

        # Pass 2: Bridge short local indel/superbubble branches (<= 15 steps) along polarity-normalized contig walks inside an inverted block
        for g_id, contigs in self.replicon_map.items():
            for c_id, feat_list in contigs.items():
                is_rc = (self.contig_polarity.get((g_id, c_id), 0) == 1)
                norm_feats = list(reversed(feat_list)) if is_rc else feat_list
                norm_nodes = []
                for f_id in norm_feats:
                    pg_id = self.feature_index[f_id].pg_assignment
                    if pg_id is not None and (not norm_nodes or norm_nodes[-1] != pg_id):
                        norm_nodes.append(pg_id)
                idx_w = 0
                while idx_w < len(norm_nodes) - 1:
                    u_start = norm_nodes[idx_w]
                    if u_start in inv_graph and inv_graph.degree(u_start) > 0:
                        for j_w in range(idx_w + 2, min(len(norm_nodes), idx_w + 16)):
                            u_end = norm_nodes[j_w]
                            if u_end in inv_graph and inv_graph.degree(u_end) > 0:
                                inter_nodes = set(norm_nodes[idx_w + 1:j_w])
                                if has_local_alt_path(u_start, u_end, banned_nodes=inter_nodes, max_hops=15):
                                    for k_w in range(idx_w, j_w):
                                        na, nb = norm_nodes[k_w], norm_nodes[k_w + 1]
                                        if na != nb and self.pg_graph.has_edge(na, nb):
                                            self.pg_graph.edges[na, nb]["inverted_block"] = True
                                            inv_graph.add_edge(na, nb)
                                break
                    idx_w += 1

        # Pass 3: Synchronize node-level inverted_block attribute with active inverted block edges
        for n in self.pg_graph.nodes():
            self.pg_graph.nodes[n]["inverted_block"] = bool(n in inv_graph and inv_graph.degree(n) > 0)

        inversion_events = nx.number_connected_components(inv_graph) if len(inv_graph) > 0 else 0
        self.rearrangement_junctions_count = len(rearrangement_junction_pairs)
        logging.warning(f"SV Detection Context [{self.context}]: Tagged {inversion_events} inverted components and {self.rearrangement_junctions_count} rearrangement junctions.")
        return inversion_events, sv_edges
    
    def annotate_major_blocks_tfs(self, min_node_fraction=0.05):
        """
        Identifies major blocks using a Stack-Based Consensus Walk with TF-IDF thread weighting.
        Threads through Paralog Hubs by tracking physical sequence (contig) momentum,
        absorbs intra-block bubbles/islands into their host block, and classifies
        cross-replicon bridges/hubs as 'Replicon Bridge'.
        """
        # We walk the undirected graph to allow bidirectional replicon tracing
        undirected_pg = self.get_undirected_pg_graph()
        momentum_key = 'genomes' if self.context == 'feature' else 'sequences'

        # 0. Pre-compute Contig/Genome TF-IDF Weights (Completeness x Structural Fidelity)
        #    and Contig Terminal Windows (to distinguish sequential draft-contig tiling from parallel replicons)
        seq_to_genome = {}
        tf_weight = {}
        seq_terminal_nodes = {}
        term_win = max(1, self.ksize)
        for g_id, contigs in self.replicon_map.items():
            g_total = max(1, sum(len(f_arr) for f_arr in contigs.values()))
            for c_id, f_arr in contigs.items():
                seq_to_genome[c_id] = g_id
                tf_weight[c_id] = float(len(f_arr)) / float(g_total)
                assigned_pgs = [
                    self.feature_index[f].pg_assignment
                    for f in f_arr
                    if self.feature_index[f].pg_assignment is not None
                ]
                term_set = seq_terminal_nodes.setdefault(c_id, set())
                if assigned_pgs:
                    term_set.update(assigned_pgs[:term_win])
                    term_set.update(assigned_pgs[-term_win:])
            if momentum_key == 'genomes':
                max_c = max((len(f_arr) for f_arr in contigs.values()), default=0)
                tf_weight[g_id] = float(max_c) / float(g_total)

        def is_terminal_tile(seq_id, u_node, v_node, active_genomes_on_edge):
            g_id = seq_to_genome.get(seq_id)
            if g_id and g_id in active_genomes_on_edge:
                return False
            term_nodes = seq_terminal_nodes.get(seq_id)
            if not term_nodes:
                return False
            return (u_node in term_nodes) or (v_node in term_nodes)

        promiscuity_flags = {'inter_contig_rearrangement', 'breakpoint_junction', 'repeat_fragmentation_junction', 'alt_path_junction', 'bridge_junction'}
        promiscuity_hits = collections.defaultdict(int)
        for u, v, d in undirected_pg.edges(data=True):
            if any(d.get(flag) for flag in promiscuity_flags):
                for t in d.get(momentum_key, set()):
                    promiscuity_hits[t] += 1

        thread_weight = {
            t: tf_weight.get(t, 0.01) / (1.0 + promiscuity_hits.get(t, 0))
            for t in tf_weight
        }
        def get_t_weight(t):
            return thread_weight.get(t, 0.01 / (1.0 + promiscuity_hits.get(t, 0)))

        # Sort edges by TF-IDF weight sum (then edge weight) so we seed the most complete, faithful Highways first
        edges_sorted = sorted(
            undirected_pg.edges(data=True),
            key=lambda x: (sum(get_t_weight(t) for t in x[2].get(momentum_key, set())), x[2].get('weight', 0)),
            reverse=True
        )
        
        # Initialize unvisited edges with their available sequence threads (using sorted tuple keys to avoid directionality issues)
        unvisited_edges = {}
        for u, v, d in edges_sorted:
            edge_tuple = (min(u, v), max(u, v))
            unvisited_edges[edge_tuple] = {
                'data': d,
                'threads': set(d.get(momentum_key, set()))
            }
        
        block_id = 1
        block_manifest = []
        block_threads = {}
        claimed_major_nodes = set()
        small_walks = []
        
        # Initialize default edge and node blocks on the Directed Graph
        for u, v in self.pg_graph.edges():
            self.pg_graph.edges[u, v]['block'] = "Fragment"
            self.pg_graph.edges[u, v]['block_set'] = set()
        for n in self.pg_graph.nodes():
            self.pg_graph.nodes[n]['block'] = set()
            
        total_nodes = self.pg_graph.number_of_nodes()
        min_nodes_req = total_nodes * min_node_fraction
        # Exclude intra_contig_rearrangement and local collinear alternative_path islands so intra-replicon variants do not shatter a chromosome
        junction_flags = {'bridge_junction', 'breakpoint_junction', 'repeat_fragmentation_junction',
                          'translocation_bridge', 'genomic_rearrangement', 'inter_contig_rearrangement'}
        seed_exclude_flags = junction_flags | {'alt_path_junction', 'alternative_path'}
        
        while True:
            # 1. Find the heaviest unvisited edge that still has threads (and is not a structural junction) to seed a new Block
            seed_edge = None
            for e, info in unvisited_edges.items():
                if len(info['threads']) > 0 and not any(info['data'].get(flag) for flag in seed_exclude_flags):
                    seed_edge = e
                    break
            
            if not seed_edge:
                break
                
            current_block = f"Block_{block_id}"
            current_nodes = set([seed_edge[0], seed_edge[1]])
            current_edges = [seed_edge]
            
            momentum_set = set(unvisited_edges[seed_edge]['threads'])
            walk_all_threads = set(momentum_set)
            unvisited_edges[seed_edge]['threads'].clear()
            
            stack = [(seed_edge[0], momentum_set), (seed_edge[1], momentum_set)]
            
            # 2. TFS Stack Traversal (weight-prioritized with TF-IDF Replicon Exclusivity Guard)
            while stack:
                curr_node, momentum = stack.pop()
                curr_node_flags = self.pg_graph.nodes[curr_node]
                mom_genomes = {seq_to_genome[s] for s in momentum if s in seq_to_genome} if momentum_key == 'sequences' else set(momentum)
                
                candidates = []
                for nxt in undirected_pg.neighbors(curr_node):
                    edge_tuple = (min(curr_node, nxt), max(curr_node, nxt))
                    if edge_tuple not in unvisited_edges:
                        continue
                    info = unvisited_edges[edge_tuple]
                    nxt_data = info['data']
                    
                    # RULE 2: Never follow a cross-replicon structural junction edge
                    if any(nxt_data.get(flag) for flag in junction_flags):
                        continue
                        
                    remaining_edge_threads = set(info['threads'])
                    overlap = momentum.intersection(remaining_edge_threads)
                    if not overlap:
                        continue
                        
                    all_edge_threads = set(nxt_data.get(momentum_key, remaining_edge_threads))
                    active_edge_genomes = (
                        {seq_to_genome[s] for s in (momentum & all_edge_threads) if s in seq_to_genome}
                        if momentum_key == 'sequences'
                        else set()
                    )
                    continuing_w = sum(get_t_weight(s) for s in overlap)
                    competing_w = 0.0
                    if momentum_key == 'sequences' and mom_genomes:
                        competing_w = sum(
                            get_t_weight(s) for s in (all_edge_threads - momentum)
                            if seq_to_genome.get(s) in mom_genomes
                            and not is_terminal_tile(s, curr_node, nxt, active_edge_genomes)
                        )
                        # TF-IDF Replicon Exclusivity Guard: Do not bleed into a second replicon via a minority thread
                        if not nxt_data.get('is_scaffold_path') and competing_w > continuing_w:
                            continue
                            
                    candidates.append((continuing_w, edge_tuple, nxt, info, nxt_data, remaining_edge_threads, active_edge_genomes))
                
                # Sort ascending so the highest TF-IDF weighted continuation is pushed last and popped first (classic TFS)
                candidates.sort(key=lambda x: x[0])
                
                for continuing_w, edge_tuple, nxt, info, nxt_data, remaining_edge_threads, active_edge_genomes in candidates:
                    # Re-verify overlap in case threads were updated
                    actual_overlap = momentum.intersection(info['threads'])
                    if not actual_overlap:
                        continue
                    current_edges.append(edge_tuple)
                    current_nodes.add(nxt)
                    
                    # RULE 1: MOMENTUM LOCK at Conflict Nodes (unless explicitly traversing an in-line scaffold join)
                    if not nxt_data.get('is_scaffold_path') and any(
                        curr_node_flags.get(flag)
                        for flag in ["synteny_breakpoint", "repeat_ambiguity_fragmentation", "alternative_path", "translocation_bridge"]
                    ):
                        new_momentum = momentum
                    elif momentum_key == 'sequences' and not nxt_data.get('is_scaffold_path'):
                        safe_recruit = {
                            s for s in info['threads']
                            if s in momentum
                            or seq_to_genome.get(s) not in mom_genomes
                            or is_terminal_tile(s, curr_node, nxt, active_edge_genomes)
                        }
                        new_momentum = momentum.union(safe_recruit)
                    else:
                        new_momentum = momentum.union(info['threads'])
                        
                    info['threads'] -= (new_momentum & info['threads'])
                    walk_all_threads.update(new_momentum)
                    stack.append((nxt, new_momentum))
            
            # 3. Evaluate Marginal (Uncovered) Block Support
            novel_nodes = current_nodes - claimed_major_nodes
            if len(novel_nodes) >= min_nodes_req:
                final_block_label = current_block
                block_manifest.append(current_block)
                block_threads[final_block_label] = walk_all_threads
                claimed_major_nodes.update(current_nodes)
                block_id += 1
                
                # 4. Apply Major Block Labels to the DIRECTED graph
                for u, v in current_edges:
                    if self.pg_graph.has_edge(u, v):
                        self.pg_graph.edges[u, v]['block_set'].add(final_block_label)
                    if self.pg_graph.has_edge(v, u):
                        self.pg_graph.edges[v, u]['block_set'].add(final_block_label)
                for n in current_nodes:
                    self.pg_graph.nodes[n]['block'].add(final_block_label)
            else:
                small_walks.append((current_nodes, current_edges, walk_all_threads))

        # 4.5 Cleanup Pass: Absorb intra-block variants into their host Block, classify cross-replicon hubs/bridges as 'Replicon Bridge'
        def set_undirected_edge_block(u, v, label, replace=False):
            for a, b in ((u, v), (v, u)):
                if self.pg_graph.has_edge(a, b):
                    if replace:
                        self.pg_graph.edges[a, b]['block_set'] = {label}
                    else:
                        self.pg_graph.edges[a, b]['block_set'].add(label)

        def get_undirected_edge_blocks(u, v):
            bset = set()
            if self.pg_graph.has_edge(u, v):
                bset |= self.pg_graph.edges[u, v].get('block_set', set())
            if self.pg_graph.has_edge(v, u):
                bset |= self.pg_graph.edges[v, u].get('block_set', set())
            return bset

        node_major_blocks = {n: set(self.pg_graph.nodes[n]['block']) for n in self.pg_graph.nodes()}

        # Step A: Evaluate small non-junction walks (< min_nodes_req)
        #   - Touches strictly 1 Major Block -> absorb into that host Major Block (never create connected 'Fragment' spurs)
        #   - Touches >= 2 Major Blocks -> leave unassigned for Step B cross-block bridge/cassette classification
        #   - Touches 0 Major Blocks -> disconnected unplaced 'Fragment'
        for sw_nodes, sw_edges, sw_threads in small_walks:
            boundary_major = set()
            for n in sw_nodes:
                if node_major_blocks.get(n):
                    boundary_major |= {b for b in node_major_blocks[n] if b.startswith("Block_")}
            if len(boundary_major) == 1:
                host_block = next(iter(boundary_major))
                for u, v in sw_edges:
                    set_undirected_edge_block(u, v, host_block)
                for n in sw_nodes:
                    if not node_major_blocks.get(n):
                        self.pg_graph.nodes[n]['block'].add(host_block)
                        node_major_blocks[n].add(host_block)
            elif len(boundary_major) == 0:
                for u, v in sw_edges:
                    if not get_undirected_edge_blocks(u, v):
                        set_undirected_edge_block(u, v, "Fragment")
                for n in sw_nodes:
                    if not self.pg_graph.nodes[n]['block']:
                        self.pg_graph.nodes[n]['block'].add("Fragment")

        # Step B: Evaluate remaining unassigned edges (junctions, alternative_path bridges, cross-replicon links).
        # A multi-block component or shared node is classified as 'Replicon Bridge' ONLY when at least one single
        # contiguous sequence (contig walk) physically traverses >= 2 distinct Major Blocks across it.
        seq_major_blocks = collections.defaultdict(set)
        seq_block_support = collections.defaultdict(collections.Counter)
        seq_total_edges = collections.Counter()
        for u, v, d in self.pg_graph.edges(data=True):
            for s in d.get('sequences', set()):
                seq_total_edges[s] += 1
            mbs = {b for b in d.get('block_set', set()) if b.startswith("Block_")}
            if len(mbs) == 1:
                mb = next(iter(mbs))
                for s in d.get('sequences', set()):
                    seq_block_support[s][mb] += 1
        for s, blk_counts in seq_block_support.items():
            min_res = self.ksize if seq_total_edges[s] >= (2 * self.ksize) else 1
            for mb, cnt in blk_counts.items():
                if cnt >= min_res:
                    seq_major_blocks[s].add(mb)
            if not seq_major_blocks[s] and blk_counts:
                seq_major_blocks[s].add(blk_counts.most_common(1)[0][0])
        for n, d in self.pg_graph.nodes(data=True):
            mbs = {b for b in d.get('block', set()) if b.startswith("Block_")}
            if len(mbs) == 1:
                mb = next(iter(mbs))
                for g_id, c_dict in d.get('features', {}).items():
                    if g_id in ("info", "md5", "start", "end") or not isinstance(c_dict, dict):
                        continue
                    for s in c_dict.keys():
                        if s not in seq_block_support:
                            seq_major_blocks[s].add(mb)
        bridging_sequences = {s for s, mbs in seq_major_blocks.items() if len(mbs) >= 2}

        def non_bridging_major_blocks(seq_iter):
            return {
                b
                for s in seq_iter
                if s not in bridging_sequences
                for b in seq_major_blocks.get(s, ())
            }

        def dominant_major_block(seq_iter, candidate_blocks):
            counts = collections.Counter()
            for s in seq_iter:
                for b in candidate_blocks:
                    if b in seq_major_blocks.get(s, ()):
                        counts[b] += 1
            return max(candidate_blocks, key=lambda b: (counts[b], -int(b.split("_")[1]) if "_" in b and b.split("_")[1].isdigit() else 0, b))

        unassigned_adj = collections.defaultdict(list)
        unassigned_edge_set = set()
        for u, v in undirected_pg.edges():
            if not get_undirected_edge_blocks(u, v):
                e_tup = (min(u, v), max(u, v))
                unassigned_edge_set.add(e_tup)
                unassigned_adj[u].append((v, e_tup))
                unassigned_adj[v].append((u, e_tup))

        visited_unassigned_edges = set()
        for start_e in list(unassigned_edge_set):
            if start_e in visited_unassigned_edges:
                continue
            comp_edges = set([start_e])
            visited_unassigned_edges.add(start_e)
            comp_nodes = set([start_e[0], start_e[1]])
            q = collections.deque([start_e[0], start_e[1]])
            while q:
                curr = q.popleft()
                # Treat already-labeled nodes (Block_k or Fragment) as boundary terminals so distinct bridges don't fuse through an anchor
                if self.pg_graph.nodes[curr]['block'] and curr not in (start_e[0], start_e[1]):
                    continue
                if self.pg_graph.nodes[curr]['block'] and curr in (start_e[0], start_e[1]):
                    # Only expand out of start_e's endpoints if they are unlabeled internal nodes
                    continue
                for nbr, e_tup in unassigned_adj[curr]:
                    if e_tup not in visited_unassigned_edges:
                        visited_unassigned_edges.add(e_tup)
                        comp_edges.add(e_tup)
                        comp_nodes.add(nbr)
                        q.append(nbr)

            boundary_nodes = {n for n in comp_nodes if self.pg_graph.nodes[n]['block']}
            internal_nodes = comp_nodes - boundary_nodes
            touched_labels = set().union(*(self.pg_graph.nodes[b]['block'] for b in boundary_nodes)) if boundary_nodes else set()
            touched_major = {lbl for lbl in touched_labels if lbl.startswith("Block_")}
            comp_threads = set().union(*(undirected_pg.edges[u, v].get(momentum_key, set()) for u, v in comp_edges))
            comp_seqs = set().union(*(undirected_pg.edges[u, v].get('sequences', set()) for u, v in comp_edges))

            if len(touched_major) >= 2:
                if comp_seqs & bridging_sequences:
                    for u, v in comp_edges:
                        set_undirected_edge_block(u, v, "Replicon Bridge")
                    for n in internal_nodes:
                        self.pg_graph.nodes[n]['block'].add("Replicon Bridge")
                else:
                    # Zero sequences traverse between Major Blocks here: mark shared trans-block segments as 'Mobile Cassette',
                    # and single-block entry/exit attachments with their sequence-supported host Major Block
                    for u, v in comp_edges:
                        eseqs = undirected_pg.edges[u, v].get('sequences', set())
                        eblocks_nb = non_bridging_major_blocks(eseqs)
                        eblk = "Mobile Cassette" if len(eblocks_nb) >= 2 else dominant_major_block(eseqs or comp_seqs, touched_major)
                        set_undirected_edge_block(u, v, eblk)
                    for n in internal_nodes:
                        nseqs_int = {
                            s
                            for g_id, c_dict in self.pg_graph.nodes[n].get('features', {}).items()
                            if g_id not in ("info", "md5", "start", "end") and isinstance(c_dict, dict)
                            for s in c_dict.keys()
                        }
                        nblocks_nb = non_bridging_major_blocks(nseqs_int)
                        nblk = "Mobile Cassette" if len(nblocks_nb) >= 2 else dominant_major_block(nseqs_int or comp_seqs, touched_major)
                        self.pg_graph.nodes[n]['block'].add(nblk)
                continue
            elif len(touched_major) == 1 and "Fragment" not in touched_labels and len(boundary_nodes) >= 1:
                target_label = next(iter(touched_major))
            else:
                target_label = "Fragment"

            for u, v in comp_edges:
                set_undirected_edge_block(u, v, target_label)
            for n in internal_nodes:
                self.pg_graph.nodes[n]['block'].add(target_label)

        # Step C: Resolve final block labels:
        #   - 'Replicon Bridge' when at least one single sequence physically spans >= 2 Major Blocks across the locus
        #   - 'Mobile Cassette' when shared across separate non-bridging replicons of >= 2 Major Blocks (trans mobility)
        has_replicon_bridge = False
        has_mobile_cassette = False
        has_fragment = False

        for n, d in self.pg_graph.nodes(data=True):
            blocks = d.get('block', set())
            major_only = {b for b in blocks if b.startswith("Block_")}
            nseqs = {
                s
                for g_id, c_dict in d.get('features', {}).items()
                if g_id not in ("info", "md5", "start", "end") and isinstance(c_dict, dict)
                for s in c_dict.keys()
            }
            nb_major = non_bridging_major_blocks(nseqs)
            eff_major = major_only | nb_major
            if "Replicon Bridge" in blocks or (len(eff_major) > 1 and (nseqs & bridging_sequences)):
                d['block'] = "Replicon Bridge"
                has_replicon_bridge = True
            elif "Mobile Cassette" in blocks or len(nb_major) >= 2 or len(major_only) > 1:
                d['block'] = "Mobile Cassette"
                has_mobile_cassette = True
            elif len(eff_major) == 1:
                d['block'] = next(iter(eff_major))
            else:
                d['block'] = "Fragment"
                has_fragment = True

        undir_edge_info = {}
        for u, v, d in self.pg_graph.edges(data=True):
            key = (u, v) if str(u) <= str(v) else (v, u)
            entry = undir_edge_info.setdefault(key, {"blocks": set(), "seqs": set()})
            entry["blocks"].update(d.get('block_set', set()))
            entry["seqs"].update(d.get('sequences', set()))

        for u, v, d in self.pg_graph.edges(data=True):
            d.pop('block_set', None)
            key = (u, v) if str(u) <= str(v) else (v, u)
            ublocks = undir_edge_info[key]["blocks"]
            useqs = undir_edge_info[key]["seqs"]
            major_only = {b for b in ublocks if b.startswith("Block_")}
            nb_major = non_bridging_major_blocks(useqs)
            eff_major = major_only | nb_major
            touches_replicon_bridge = (
                self.pg_graph.nodes[u].get('block') == "Replicon Bridge"
                or self.pg_graph.nodes[v].get('block') == "Replicon Bridge"
            )
            touches_mobile_cassette = (
                self.pg_graph.nodes[u].get('block') == "Mobile Cassette"
                or self.pg_graph.nodes[v].get('block') == "Mobile Cassette"
            )
            if "Replicon Bridge" in ublocks or touches_replicon_bridge or (len(eff_major) > 1 and (useqs & bridging_sequences)):
                d['block'] = "Replicon Bridge"
                has_replicon_bridge = True
            elif "Mobile Cassette" in ublocks or touches_mobile_cassette or len(nb_major) >= 2 or len(major_only) > 1:
                d['block'] = "Mobile Cassette"
                has_mobile_cassette = True
            elif len(eff_major) >= 1:
                d['block'] = dominant_major_block(useqs, eff_major) if len(eff_major) > 1 else next(iter(eff_major))
            else:
                d['block'] = "Fragment"
                has_fragment = True

        if has_replicon_bridge and "Replicon Bridge" not in block_manifest:
            block_manifest.append("Replicon Bridge")
        if has_mobile_cassette and "Mobile Cassette" not in block_manifest:
            block_manifest.append("Mobile Cassette")
        if has_fragment and "Fragment" not in block_manifest:
            block_manifest.append("Fragment")

        logging.warning(f"Block Detection (TFS Momentum): Found {block_id - 1} major blocks.")
        return block_manifest
    
    def export_gfa(self, gfa_file):
        """
        Exports the PS-graph to GFA v1.1 format.
        Nodes -> Segments (S), Edges -> Links (L), Sequences -> Walks (W).
        """
        logging.warning(f"Exporting GFA v1.1 to {gfa_file}")
        with open(gfa_file, 'w') as out:
            # Header
            out.write("H\tVN:Z:1.1\n")
            
            # 1. Write Segments (Nodes)
            for n, d in self.pg_graph.nodes(data=True):
                # In finalizeGraphAttr: 'family' holds the ID, 'label' holds the function string
                fam_id = d.get('family', 'unknown_fam')
                function_desc = d.get('label', 'hypothetical protein')
                dv = d.get('diversity', 0.0)
# Dynamically bundle all active boolean flags into a single comma-separated GFA tag
                node_bools = [k for k in ["repeat_ambiguity", "remote_cnv", "assembly_repeat_break", "synteny_breakpoint", "repeat_ambiguity_fragmentation", "alternative_path", "translocation_bridge", "is_scaffold_path", "inverted_block"] if d.get(k)]
                nc_tag = f"\tnc:Z:{','.join(node_bools)}" if node_bools else ""
                al = d.get('alternate', 0)
                cnv = d.get('cnv_cluster_id', 0)

                node_len = d.get('length', 1)

                # Make a Bandage-friendly, space-free Segment Name (e.g., "0_PGF_12345")
                clean_fam_id = str(fam_id).replace(" ", "_")
                segment_name = f"{n}_{clean_fam_id}"
                
                # Tags: fm = family ID, fn = function (spaces are allowed in Z tags), LN = visual length
                tags = f"fm:Z:{fam_id}\tfn:Z:{function_desc}\tdv:f:{dv:.4f}\tcv:i:{cnv}\tLN:i:{node_len}{nc_tag}"
                al = d.get('alternate', 0)                
                out.write(f"S\t{segment_name}\t*\t{tags}\n")
                
            # 2. Write Links (Edges)
            for u, v, d in self.pg_graph.edges(data=True):
                seq_count = len(d.get('sequences', set()))
                gen_count = len(d.get('genomes', set()))
                
                # Format the u and v names to match the new Segment names
                u_node = self.pg_graph.nodes[u]
                v_node = self.pg_graph.nodes[v]
                u_fam = str(u_node.get('family', 'unknown')).replace(" ", "_")
                v_fam = str(v_node.get('family', 'unknown')).replace(" ", "_")
                
                u_name = f"{u}_{u_fam}"
                v_name = f"{v}_{v_fam}"
                
                # Assign GFA tags for overlapping SVs
                sv_tags = ""
                if d.get("inverted_block"):
                    sv_tags += "\tib:i:1"
                
                # Dynamically bundle all active boolean flags into a single comma-separated GFA tag
                edge_bools = [k for k in ['inter_contig_rearrangement', 'intra_contig_rearrangement', "alt_path_junction", "bridge_junction", "breakpoint_junction", "repeat_fragmentation_junction", "repeat_ambiguity_detour", "is_scaffold_path", "alternative_path", "translocation_bridge"] if d.get(k)]
                if edge_bools:
                    sv_tags += f"\tjt:Z:{','.join(edge_bools)}"
                    
                # Output topology
                out.write(f"L\t{u_name}\t+\t{v_name}\t+\t0M\twc:i:{seq_count}\tgc:i:{gen_count}{sv_tags}\n")
                
            # 3. Write Walks (Genome Paths)
            for genome_id, contigs in self.replicon_map.items():
                for contig_id, features in contigs.items():
                    path =[]
                    prev_pg_id = None
                    for f_id in features:
                        pg_id = self.feature_index[f_id].pg_assignment
                        if pg_id is None:
                            continue
                            
                        # Format the path segment to match the new Segment names
                        pg_node = self.pg_graph.nodes[pg_id]
                        fam = str(pg_node.get('family', 'unknown')).replace(" ", "_")
                        segment_name = f"{pg_id}_{fam}"
                        
                        orient = ">"
                        if prev_pg_id is not None:
                            # Strand detection heuristic for inversion
                            if not self.pg_graph.has_edge(prev_pg_id, pg_id) and self.pg_graph.has_edge(pg_id, prev_pg_id):
                                orient = "<"
                                
                        path.append(f"{orient}{segment_name}")
                        prev_pg_id = pg_id
                        
                    if path:
                        path_str = "".join(path)
                        # W format: Sample Hap Index SeqID Start End Path
                        out.write(f"W\t{genome_id}\t1\t{contig_id}\t0\t{len(path)}\t{path_str}\n")

    #called after all features have been processed so that can flip them
    #and so that those that contain an anchor node can be added the anchor_instance_keys lookup
    def finalizeInstanceKeys(self):
        f=0
        while f < len(self.feature_index):
            if self.feature_index[f].instance_key !=None: #if its None then the contig wasn't big enough to create a node
                lv = [int(i) for i in self.feature_index[f].instance_key.split(".")]
                instance_reverse, instance_palindrome = self.flipKmer(lv)
                #the function actually flips the kmer
                #if instance_reverse:
                #    lv.reverse()
                instance_key_orig = ".".join(str(i) for i in lv)
                self.feature_index[f].instance_key = instance_key_orig+"."+str(self.feature_index[f].repeat_num)+"r"
                # if the instance key has a single anchor node in it then it is an anchor instance key
                if instance_key_orig in self.anchor_instance_keys:
                    self.anchor_instance_keys[instance_key_orig][1].append(f)
                else:
                    #check to see if any of the instances are anchor nodes
                    for rf in lv:
                        if self.rf_node_index[rf].anchorNode():
                            self.anchor_instance_keys[instance_key_orig]=[None,[f]]
                            break
            f+=1


    ##This function checks whether the kmer is in the graph
    #and links kmer graph data structure appropriately
    #store kmers according to the combined protein family ids, and a set of IDs for which kmer comes next
        #id of prev kmer, id of this kmer, information about this kmer, whether this kmer has been reversed
    def addRFNode(self, feature_list):
        reverse,palindrome,feature_indices,kmer_key=self.hashKmer(feature_list)#put IDs together to make kmer
        nodeID=None
        duplicate=False
        dup_number=0
        if not kmer_key in self.kmerLookup:
            nodeID = len(self.rf_node_index)
            self.rf_node_index.append(rfNode(nodeID, feature_indices, self.ksize, reverse, palindrome))
            self.cur_rf_node=self.rf_node_index[-1]
            self.kmerLookup[kmer_key]=self.rf_node_index[-1]
        else:
            duplicate=kmer_key in self.context_bin
            self.cur_rf_node=self.kmerLookup[kmer_key]
            self.cur_rf_node.addFeatures(reverse, feature_indices)
            if duplicate:
                self.cur_rf_node.duplicate=True
                dup_number=1
        if self.context != "feature":
            self.context_bin.add(kmer_key)
        self.rf_graph.add_node(self.cur_rf_node.nodeID, label=kmer_key, duplicate=dup_number)
        if not duplicate:
            self.cur_rf_node.numBins+=1
        if self.traverse_priority == "area":
            self.contig_to_rf.setdefault(feature_list[0].contig_id,[]).append(self.cur_rf_node.nodeID)

        #here we add a key that marks which kmers the feature occurs in for later disambiguation
        for f in feature_indices:
            if self.feature_index[f].instance_key == None:
                self.feature_index[f].instance_key= str(self.cur_rf_node.nodeID)
            else:
                self.feature_index[f].instance_key += "."+str(self.cur_rf_node.nodeID)

        #add information regarding which end of this rf-node the features are on
        self.feature_index[feature_indices[0]].addEndInfo(self.cur_rf_node.nodeID, feature_indices[self.ksize-1], reverse)
        self.feature_index[feature_indices[self.ksize-1]].addEndInfo(self.cur_rf_node.nodeID, feature_indices[self.ksize-1], reverse)

        #rf-edges. properties dictated by the relationship of the kmers (flipped or not)
        if self.prev_node!=None:
            if self.prev_reverse:
                if reverse: # -1 -1
                    leaving_position=self.ksize-1
                    reverse_lp=0
                else: # -1 +1
                    leaving_position=self.ksize-1
                    reverse_lp=self.ksize-1
            else:
                if reverse:# +1 -1
                    leaving_position=0
                    reverse_lp=0
                else:# +1 +1
                    leaving_position=0
                    reverse_lp=self.ksize-1

            self.feature_index[self.prev_indices[leaving_position]].addRFPointer(direction="increase", pointer=self.cur_rf_node.nodeID) #record which direction a feature is leaving the k-window and what rf-node it is traversing to
            self.feature_index[feature_indices[reverse_lp]].addRFPointer(direction="decrease", pointer=self.prev_node.nodeID) # to enable thread based navigation.
            if not self.rf_graph.has_edge(self.prev_node.nodeID, self.cur_rf_node.nodeID):
                rflip = fflip = self.prev_reverse ^ reverse #xor. if kmers are flipped relative to each other 
                if palindrome:
                    fflip = "no"
                if self.prev_node.palindrome:
                    rflip= "no"
                self.rf_graph.add_edge(self.prev_node.nodeID, self.cur_rf_node.nodeID, **{"flip":fflip,"leaving_position":leaving_position})
                self.rf_graph.add_edge(self.cur_rf_node.nodeID, self.prev_node.nodeID, **{"flip":rflip,"leaving_position":reverse_lp})
        self.prev_indices=feature_indices
        self.prev_node=self.cur_rf_node
        self.prev_reverse=reverse

    #create a kmer based on the group ids in the features. Also append the feature to a feature_index
    def hashKmer(self, feature_list):
        kmer_hash=[]
        feature_indices=[]
        for feature in feature_list:
            if not feature.group_id in self.groups_seen:
                feature.group_num=len(self.group_index)
                self.groups_seen[feature.group_id]=feature.group_num
                self.group_index.append(feature.group_num)
            else:
                feature.group_num=self.groups_seen[feature.group_id]
            kmer_hash.append(feature.group_num)
            feature_indices.append(feature.feature_id)
        reverse, palindrome = self.flipKmer(kmer_hash)
        if reverse:
            feature_indices.reverse()
        return reverse, palindrome, feature_indices, ".".join([str(i) for i in kmer_hash])
            


    def flipKmer(self, feature_list):
        i=0
        k_size=len(feature_list)
        palindrome=0
        reverse=0
        while i < (k_size // 2):
            if feature_list[i] < feature_list[k_size-(i+1)]:
                return (reverse, palindrome)
            elif feature_list[i] > feature_list[k_size-(i+1)]:
                reverse=1
                feature_list.reverse()
                return (reverse, palindrome)
            i+=1
        palindrome =1
        return (reverse, palindrome)


    def processFeatures(self):
        logging.warning("parsing features and constructing kmer graph")	
        kmer_q=deque()
        prev_feature=None
        #loop through figfams to create kmers
        repeat_num=1
        update_repeats=[]
        for feature in self.feature_parser.parse():
            if prev_feature and prev_feature.group_id == feature.group_id and prev_feature.contig_id == feature.contig_id:
                repeat_num+=1
                update_repeats.append(prev_feature)
                if self.eat_repeats:
                    continue
            else:
                if repeat_num >1:
                    update_repeats.append(prev_feature)
                    for to_up in update_repeats:
                        to_up.repeat_num =repeat_num
                repeat_num=1
                update_repeats=[]
            feature.feature_id= len(self.feature_index)
            self.feature_index.append(feature)
            if prev_feature == None or prev_feature.genome_id != feature.genome_id:
                self.trackDiversity(feature.feature_id, self.all_diversity)
            self.replicon_map.setdefault(feature.genome_id,OrderedDict()).setdefault(feature.contig_id,[]).append(feature.feature_id)
            if prev_feature and (prev_feature.contig_id != feature.contig_id or prev_feature.genome_id != feature.genome_id):
                kmer_q=deque()#clear kmer stack because switching replicons
                self.prev_node=None
                self.prev_indices=[]
            elif prev_feature and prev_feature.contig_id == feature.contig_id:
                if prev_feature.start > feature.start:
                    raise Exception("InputError")
            #depending on the context populate the context bin with appropriate ids to detect duplicates
            if self.context:
                if(prev_feature and prev_feature.getContextValue(self.context) != feature.getContextValue(self.context)):
                    self.context_bin.clear()
            kmer_q.append(feature)#append the feature to the queue
            if(len(kmer_q)>self.ksize):
                kmer_q.popleft()
                self.addRFNode(kmer_q)
            elif(len(kmer_q)== self.ksize):
                self.addRFNode(kmer_q)#right now only passing in the last figfams information
            else:#kmer size is less than ksize
                kmer=None
            prev_feature=feature
        if self.debug: nx.set_node_attributes(self.rf_graph, "visit", "")


    def compute_contig_polarities(self):
        """
        Aligns contig orientations across shared canonical k-mers (rfNodes)
        using purity-weighted conflict-free backbone voting so that contigs
        assembled on the reverse-complement strand are normalized to the
        reference orientation, while intra-contig inversions are preserved.
        """
        self.contig_polarity = {}
        contig_rf = collections.defaultdict(dict)  # (g_id, c_id) -> {rf_id: +1/-1}
        pair_votes = collections.defaultdict(lambda: [0, 0])  # (k1, k2) -> [same, opp]
        for rf_node in self.rf_node_index:
            if getattr(rf_node, "palindrome", 0):
                continue
            c0 = {(self.feature_index[f].genome_id, self.feature_index[f].contig_id) for f in rf_node.features[0]}
            c1 = {(self.feature_index[f].genome_id, self.feature_index[f].contig_id) for f in rf_node.features[1]}
            both = c0 & c1
            c0 -= both
            c1 -= both
            for ca in c0:
                contig_rf[ca][rf_node.nodeID] = 1
            for cb in c1:
                contig_rf[cb][rf_node.nodeID] = -1
            c0_list = sorted(c0)
            c1_list = sorted(c1)
            for i in range(len(c0_list)):
                ca = c0_list[i]
                for j in range(i + 1, len(c0_list)):
                    cb = c0_list[j]
                    pair_votes[(ca, cb)][0] += 1
                    pair_votes[(cb, ca)][0] += 1
                for cb in c1_list:
                    pair_votes[(ca, cb)][1] += 1
                    pair_votes[(cb, ca)][1] += 1
            for i in range(len(c1_list)):
                ca = c1_list[i]
                for j in range(i + 1, len(c1_list)):
                    cb = c1_list[j]
                    pair_votes[(ca, cb)][0] += 1
                    pair_votes[(cb, ca)][0] += 1

        all_contigs = []
        contig_len = {}
        contig_order_idx = {}
        for g_id, c_dict in self.replicon_map.items():
            for c_id, f_list in c_dict.items():
                key = (g_id, c_id)
                if key not in contig_len:
                    contig_order_idx[key] = len(all_contigs)
                    all_contigs.append(key)
                    contig_len[key] = len(f_list)

        adj = collections.defaultdict(dict)
        for (ca, cb), (same, opp) in pair_votes.items():
            min_rf = min(len(contig_rf[ca]), len(contig_rf[cb]))
            min_req = min(5, max(1, min_rf // 2))
            if same + opp >= min_req:
                adj[ca][cb] = (same, opp)

        def seed_score(c):
            tot_pw = 0.0
            for nb, (s, o) in adj[c].items():
                w = s + o
                if w > 0:
                    diff = abs(s - o)
                    tot_pw += diff * ((diff / w) ** 2)
            return (tot_pw, contig_len[c], -contig_order_idx[c])

        seed_order = sorted(all_contigs, key=seed_score, reverse=True)
        components = []

        for seed in seed_order:
            if seed in self.contig_polarity:
                continue
            self.contig_polarity[seed] = 0
            assigned_in_comp = {seed}
            while True:
                unanimous_rf_sign = {}
                any_rf_votes = collections.defaultdict(lambda: [0, 0])
                for u in assigned_in_comp:
                    pu = -1 if self.contig_polarity[u] == 1 else 1
                    for rf_id, s in contig_rf[u].items():
                        if s * pu == 1:
                            any_rf_votes[rf_id][0] += 1
                        else:
                            any_rf_votes[rf_id][1] += 1
                for rf_id, (pos_c, neg_c) in any_rf_votes.items():
                    if pos_c > 0 and neg_c == 0:
                        unanimous_rf_sign[rf_id] = 1
                    elif neg_c > 0 and pos_c == 0:
                        unanimous_rf_sign[rf_id] = -1

                best_cand = None
                best_key = (-1, -1.0, -1, -1)
                best_pol = 0
                for cand in all_contigs:
                    if cand in self.contig_polarity or cand not in adj:
                        continue
                    if not any(u in adj[cand] for u in assigned_in_comp):
                        continue
                    u_same = u_opp = 0
                    all_same = all_opp = 0
                    for rf_id, s in contig_rf[cand].items():
                        if rf_id in unanimous_rf_sign:
                            if s == unanimous_rf_sign[rf_id]:
                                u_same += 1
                            else:
                                u_opp += 1
                        if rf_id in any_rf_votes:
                            all_same += any_rf_votes[rf_id][0 if s == 1 else 1]
                            all_opp += any_rf_votes[rf_id][1 if s == 1 else 0]
                    min_req = min(5, max(1, len(contig_rf[cand]) // 2))
                    if u_same + u_opp >= min_req:
                        w = u_same + u_opp
                        diff = abs(u_same - u_opp)
                        pw = diff * ((diff / w) ** 2)
                        key = (1, pw, w, -contig_order_idx[cand])
                        c_pol = 1 if u_opp > u_same else 0
                    elif all_same + all_opp > 0:
                        w = all_same + all_opp
                        diff = abs(all_same - all_opp)
                        pw = diff * ((diff / w) ** 2)
                        key = (0, pw, w, -contig_order_idx[cand])
                        c_pol = 1 if all_opp > all_same else 0
                    else:
                        continue
                    if key > best_key:
                        best_key = key
                        best_cand = cand
                        best_pol = c_pol
                if best_cand is None:
                    break
                self.contig_polarity[best_cand] = best_pol
                assigned_in_comp.add(best_cand)
            components.append(assigned_in_comp)

        # Post-refinement pass against the unanimous conflict-free backbone of each component
        for comp in components:
            if len(comp) <= 1:
                continue
            for _ in range(5):
                changed = False
                for gc in sorted(comp, key=lambda x: (contig_len[x], contig_order_idx[x])):
                    u_same = u_opp = 0
                    shared_total = 0
                    for rf_id, s in contig_rf[gc].items():
                        pos_c = neg_c = 0
                        for u in comp:
                            if u == gc or rf_id not in contig_rf[u]:
                                continue
                            ns = contig_rf[u][rf_id] * (-1 if self.contig_polarity[u] == 1 else 1)
                            if ns == 1:
                                pos_c += 1
                            else:
                                neg_c += 1
                        if pos_c + neg_c > 0:
                            shared_total += 1
                        if pos_c > 0 and neg_c == 0:
                            if s == 1:
                                u_same += 1
                            else:
                                u_opp += 1
                        elif neg_c > 0 and pos_c == 0:
                            if s == -1:
                                u_same += 1
                            else:
                                u_opp += 1
                    min_unanimous = max(10, int(0.2 * shared_total)) if shared_total >= 20 else max(1, shared_total // 2)
                    if u_same + u_opp >= min_unanimous and u_same != u_opp:
                        new_p = 1 if u_opp > u_same else 0
                        if new_p != self.contig_polarity[gc]:
                            self.contig_polarity[gc] = new_p
                            changed = True
                if not changed:
                    break

            # Ensure the majority of the component (or earliest input contig on a tie) has polarity 0
            len_0 = sum(contig_len[u] for u in comp if self.contig_polarity[u] == 0)
            len_1 = sum(contig_len[u] for u in comp if self.contig_polarity[u] == 1)
            first_c = min(comp, key=lambda u: contig_order_idx[u])
            if len_1 > len_0 or (len_1 == len_0 and self.contig_polarity[first_c] == 1):
                for u in comp:
                    self.contig_polarity[u] = 1 - self.contig_polarity[u]

    def get_relative_strand(self, feat_id):
        feat = self.feature_index[feat_id]
        raw_strand = feat.strand
        if self.contig_polarity.get((feat.genome_id, feat.contig_id), 0) == 1:
            return '+' if raw_strand == '-' else '-'
        return raw_strand

    def RF_to_PG(self):
        #determine list of starting nodes
        for node in self.rf_node_index:
            if node.anchorNode():
                self.rf_starting_list.append(node)
        self.finalizeInstanceKeys()
        self.compute_contig_polarities()
        #sort by area that it will take up, then by whether it is earlier in the contig
        if self.traverse_priority == "area":
            #numBins will be the number of contexts the kmer will show up in (non-dup). this number will be inflated but correct for relative sorting.
            self.contig_weight={contig:sum([self.rf_node_index[r].numBins for r in rf_list]) for contig,rf_list in self.contig_to_rf.items()}
            temp_starting_list = [(self.rfNodeToMaxAlignArea(i.nodeID, start_tuple=True), i) for i in self.rf_starting_list] #make a list of ((weight, start), rfnode) tuples
            temp_starting_list.sort(key=lambda x: x[0][1])#first we sort by start so that lower coordinates come first (as a secondary sort criteria)
            temp_starting_list.sort(key=lambda x: x[0][0], reverse=True)#second we sort by area/weight so taht higher values come first (as a primary sort criteria)
            self.rf_starting_list=[i[1] for i in temp_starting_list]
        else:
            #start with nodes that have the most features
            self.rf_starting_list.sort(key=lambda x: x.numFeatures(), reverse=True)
        for rf_node in self.rf_starting_list:
            if rf_node.numFeatures() > 0:
                self.tfs_expand_nr(None, rf_node, None, None)
        self.resolve_separable_context_pinches()

    def resolve_separable_context_pinches(self):
        """
        Enforces the synteny-context positional orthology invariant via zero-flow-coupling vertex fission.
        Whenever an anchor k-mer homoplasy (such as independent frameshifts in paralogous operons) pinches
        two topologically disjoint syntenic walks into the same node(s) such that:
          1. At least one context unit (genome under 'genome', contig under 'contig') occupies >= 2 classes
             at interior (>= k from contig ends) positions, AND
          2. Boundary-coupled walk equivalence classes share zero flanking external nodes (zero crossover flow),
        fissions the pinched vertices along their minimum-conflict ortholog classes while preserving every
        genomic walk and registering fissioned partners in `self.pg_node_alt`.
        """
        if self.context not in ("genome", "contig") or self.pg_graph.number_of_nodes() == 0:
            return 0

        def ctx_of(gen_id, seq_id):
            return gen_id if self.context == "genome" else (gen_id, seq_id)

        def is_terminal_k(feat_id):
            for step in range(self.ksize):
                fp = feat_id + step
                fm = feat_id - step
                if fp >= len(self.feature_index) or self.feature_index[fp].rf_forward is None or self.feature_index[fp].rf_reverse is None:
                    return True
                if fm < 0 or self.feature_index[fm].rf_forward is None or self.feature_index[fm].rf_reverse is None:
                    return True
            return False

        def partition_subgraph(H):
            anchored = []
            unanchored = []
            for gen_id, contigs in self.replicon_map.items():
                for seq_id, f_arr in contigs.items():
                    assigned = [(idx_f, f_id, self.feature_index[f_id].pg_assignment) for idx_f, f_id in enumerate(f_arr) if self.feature_index[f_id].pg_assignment is not None]
                    L = len(assigned)
                    i = 0
                    while i < L:
                        if assigned[i][2] in H:
                            j = i
                            while j < L and assigned[j][2] in H:
                                j += 1
                            u_in = assigned[i - 1][2] if i > 0 else None
                            u_out = assigned[j][2] if j < L else None
                            is_int = (i >= self.ksize) and ((L - j) >= self.ksize)
                            rec = (ctx_of(gen_id, seq_id), gen_id, seq_id, u_in, [x[1] for x in assigned[i:j]], u_out, is_int)
                            if u_in is None and u_out is None:
                                unanchored.append(rec)
                            else:
                                anchored.append(rec)
                            i = j
                        else:
                            i += 1

            T = len(anchored)
            if T < 2:
                return []
            parent = list(range(T))

            def find(x):
                while parent[x] != x:
                    parent[x] = parent[parent[x]]
                    x = parent[x]
                return x

            flank_owner = {}
            for idx_t, (_, _, _, u_in, _, u_out, _) in enumerate(anchored):
                for fl in (u_in, u_out):
                    if fl is not None:
                        if fl in flank_owner:
                            ra, rb = find(idx_t), find(flank_owner[fl])
                            if ra != rb:
                                parent[ra] = rb
                        else:
                            flank_owner[fl] = idx_t

            raw_classes = collections.defaultdict(list)
            for idx_t in range(T):
                raw_classes[find(idx_t)].append(anchored[idx_t])
            if len(raw_classes) < 2:
                return []

            # Minimum-fission ortholog coloring: coalesce non-conflicting classes (e.g. allelic flank bubbles)
            ordered = sorted(raw_classes.values(), key=lambda tl: (-len(tl), min(t[2] for t in tl)))
            merged = []
            for tl in ordered:
                t_ctx = {t[0] for t in tl}
                t_int = {t[0] for t in tl if t[6]}
                placed = False
                for entry in merged:
                    if not (entry[1] & t_ctx):
                        entry[0].extend(tl)
                        entry[1].update(t_ctx)
                        entry[2].update(t_int)
                        placed = True
                        break
                if not placed:
                    merged.append([list(tl), set(t_ctx), set(t_int)])

            if len(merged) < 2:
                return []
            int_counts = collections.Counter(c for _, _, ic in merged for c in ic)
            if not any(cnt >= 2 for cnt in int_counts.values()):
                return []

            for rec in unanchored:
                placed = False
                for entry in merged:
                    if rec[0] not in entry[1]:
                        entry[0].append(rec)
                        entry[1].add(rec[0])
                        placed = True
                        break
                if not placed:
                    merged[0][0].append(rec)
                    merged[0][1].add(rec[0])

            return [m[0] for m in merged]

        total_fissioned_loci = 0
        total_minted_nodes = 0

        for _pass in range(3):
            ctx_fam_counts = collections.Counter()
            node_ctx_counts = collections.defaultdict(collections.Counter)
            node_fam = {}
            for n, d in self.pg_graph.nodes(data=True):
                for g_id, c_dict in d.get("features", {}).items():
                    if g_id in ("info", "md5", "start", "end") or not isinstance(c_dict, dict):
                        continue
                    for s_id, f_list in c_dict.items():
                        ck = ctx_of(g_id, s_id)
                        node_ctx_counts[n][ck] += len(f_list)
                        for f_id in f_list:
                            fam = self.feature_index[f_id].group_id
                            if fam:
                                node_fam[n] = fam
                                ctx_fam_counts[(ck, fam)] += 1

            viol_nodes = {n for n, cc in node_ctx_counts.items() if any(cnt >= 2 for cnt in cc.values())}
            if not viol_nodes:
                break

            amb_nodes = set(viol_nodes)
            for n, cc in node_ctx_counts.items():
                fam = node_fam.get(n)
                if fam and sum(1 for ck in cc if ctx_fam_counts[(ck, fam)] >= 2) >= 2:
                    amb_nodes.add(n)

            ug_adj = {u: (set(self.pg_graph.predecessors(u)) | set(self.pg_graph.successors(u))) for u in self.pg_graph.nodes()}
            seen_viol = set()
            base_comps = []
            for u in sorted(viol_nodes):
                if u in seen_viol:
                    continue
                comp = set()
                q = collections.deque([u])
                seen_viol.add(u)
                while q:
                    cur = q.popleft()
                    comp.add(cur)
                    for nb in ug_adj.get(cur, ()):
                        if nb in viol_nodes and nb not in seen_viol:
                            seen_viol.add(nb)
                            q.append(nb)
                base_comps.append(comp)

            claimed = set()
            fissions_this_pass = []
            for H0 in base_comps:
                if H0 & claimed:
                    continue
                H = set(H0)
                classes = []
                for _step in range(self.ksize):
                    classes = partition_subgraph(H)
                    if classes:
                        break
                    nxt = {nb for u in H for nb in ug_adj.get(u, ()) if nb in amb_nodes and nb not in H and nb not in claimed}
                    if not nxt:
                        break
                    H.update(nxt)
                if classes:
                    claimed.update(H)
                    fissions_this_pass.append((H, classes))

            if not fissions_this_pass:
                break

            all_affected_pgs = set()
            for H, classes in fissions_this_pass:
                feat_to_locus = {}
                for loc_idx, tl in enumerate(classes):
                    for _, _, _, _, f_slice, _, _ in tl:
                        for f_id in f_slice:
                            feat_to_locus[f_id] = loc_idx

                node_locus_feats = collections.defaultdict(lambda: collections.defaultdict(list))
                for v in H:
                    for g_id, c_dict in self.pg_graph.nodes[v].get("features", {}).items():
                        if g_id in ("info", "md5", "start", "end") or not isinstance(c_dict, dict):
                            continue
                        for s_id, f_list in c_dict.items():
                            for f_id in f_list:
                                node_locus_feats[v][feat_to_locus.get(f_id, 0)].append((g_id, s_id, f_id))

                split_nodes = [v for v in sorted(H) if len(node_locus_feats[v]) >= 2]
                if not split_nodes:
                    continue
                total_fissioned_loci += 1
                split_set = set(split_nodes)

                # Remove incident edges before re-inducing walk edges
                incident_edges = [
                    (u, w)
                    for u, w in self.pg_graph.edges()
                    if u in split_set or w in split_set
                ]
                for u, w in incident_edges:
                    self.pg_graph.remove_edge(u, w)

                for v in split_nodes:
                    loci_items = sorted(node_locus_feats[v].items(), key=lambda kv: (-len(kv[1]), kv[0]))
                    partner_pgs = []
                    for rank_i, (_, triples) in enumerate(loci_items):
                        if rank_i == 0:
                            target_pg = v
                        else:
                            target_pg = self.num_pg_nodes
                            self.num_pg_nodes += 1
                            self.alt_counter += 1
                            total_minted_nodes += 1
                            self.pg_graph.add_node(target_pg)
                        partner_pgs.append(target_pg)
                        all_affected_pgs.add(target_pg)

                        new_fmap = {}
                        if embed_info:
                            new_fmap["info"] = {}
                        strands_set = set()
                        by_gen_seq = collections.defaultdict(lambda: collections.defaultdict(list))
                        for g_id, s_id, f_id in triples:
                            self.feature_index[f_id].pg_assignment = target_pg
                            new_fmap.setdefault(g_id, {}).setdefault(s_id, []).append(f_id)
                            by_gen_seq[g_id][s_id].append(f_id)
                            if embed_info:
                                fo = self.feature_index[f_id]
                                new_fmap["info"].setdefault(g_id, {}).setdefault(s_id, []).append(
                                    {"md5": fo.md5, "start": fo.start, "end": fo.end}
                                )
                            strands_set.add(self.get_relative_strand(f_id))

                        first_f = triples[0][2]
                        nd = self.pg_graph.nodes[target_pg]
                        nd.clear()
                        nd["label"] = str(self.feature_index[first_f].group_num)
                        nd["features"] = new_fmap
                        nd["strands"] = strands_set
                        if len(strands_set) > 1:
                            nd["inverted_block"] = True

                        # Preserve exact residual conflict semantics if multiple occurrences remain within the same locus
                        for g_id, s_map in by_gen_seq.items():
                            if any(len(fl) > 1 for fl in s_map.values()):
                                nd["repeat_ambiguity"] = True
                            if self.context == "genome" and len(s_map) > 1:
                                all_f_g = [f_id for fl in s_map.values() for f_id in fl]
                                if all(is_terminal_k(f_id) for f_id in all_f_g):
                                    nd["assembly_repeat_break"] = True
                                else:
                                    nd["synteny_breakpoint"] = True

                    self.storeAlternates(set(partner_pgs))

            if all_affected_pgs:
                for gen_id, contigs in self.replicon_map.items():
                    for seq_id, f_arr in contigs.items():
                        is_rc = (self.contig_polarity.get((gen_id, seq_id), 0) == 1)
                        prev_f = None
                        for cur_f in f_arr:
                            if self.feature_index[cur_f].pg_assignment is None:
                                continue
                            if prev_f is not None:
                                prev_pg = self.feature_index[prev_f].pg_assignment
                                cur_pg = self.feature_index[cur_f].pg_assignment
                                if prev_pg in all_affected_pgs or cur_pg in all_affected_pgs:
                                    if (prev_f > cur_f) ^ is_rc:
                                        u_pg, v_pg = cur_pg, prev_pg
                                        e_strand = self.get_relative_strand(prev_f)
                                    else:
                                        u_pg, v_pg = prev_pg, cur_pg
                                        e_strand = self.get_relative_strand(cur_f)
                                    self.construct_pg_edge(u_pg, v_pg, gen_id, seq_id, strand=e_strand)
                            prev_f = cur_f

        if total_fissioned_loci > 0:
            # Recompute edge co-occurrence similarity_matrix cleanly from the fissioned PG-graph
            self.similarity_matrix = collections.defaultdict(lambda: collections.defaultdict(int))
            ent_key = "genomes" if self.context == "genome" else "sequences"
            for _, _, ed in self.pg_graph.edges(data=True):
                ents = list(ed.get(ent_key, ()))
                for ia in range(len(ents)):
                    ka = ents[ia]
                    for ib in range(ia + 1, len(ents)):
                        kb = ents[ib]
                        if ka != kb:
                            self.similarity_matrix[ka][kb] += 1
                            self.similarity_matrix[kb][ka] += 1
            logging.warning(
                f"Syntenic Flow Fission: Unzipped {total_fissioned_loci} zero-crossover paralog pinch loci "
                f"(+{total_minted_nodes} split ortholog nodes)."
            )
        return total_fissioned_loci

    def rfNodeToMaxAlignArea(self, rf_target_id, node_bundle=None, start_tuple=False):
        cur_weights=[]
        if node_bundle != None:
            features= sum([list(i) for i in sum(node_bundle[rf_target_id],[])], []) #a bunch of sets of features in the node bundle.
        else:
            features=sum([list(i) for i in self.rf_node_index[rf_target_id].features],[]) # get concatenated list of features
        for f in features:
            feature_obj = self.feature_index[f]
            cur_weights.append((self.contig_weight[feature_obj.contig_id], feature_obj.start))
        if start_tuple:
            cur_weights.sort(key=itemgetter(1))#first we sort by start so that lower coordinates come first (as a secondary sort criteria)
            cur_weights.sort(key=itemgetter(0), reverse=True)#second we sort by area/weight so that higher values come first (as a primary sort criteria)
            return cur_weights[0]
        else:
            return max(cur_weights, key=itemgetter(0))

    #i'm sorry universe this is going to be confusing
    #given the side of the kmer the feature is found on and its orientation relative to the kmer
    #return whether it leaves in the forward or reverse direction of the original kmer (before it was potentially flipped by hashing)
    #kmer_side=0 is left side, kmer_side=1 is right
    #orientation = 0 is increasing, orientation =1 is decreasing (feature series progression relative to kmer orientation) e.g 1,2,3 or 3,2,1
    def nextRFNode(self, kmer_side,orientation,feature):
        #left(0) and increasing(0) is the "back" of the kmer
        #right(1) and increasing(0) is the "back" of the kmer
        if (kmer_side==1 and orientation==0) or (kmer_side==0 and orientation==1):
            #progression="reverse"
            return self.feature_index[feature].rf_reverse

        #right(0) and decreasing(1) is the "front" of the kmer
        #left(1) and decreasing(1) is the "front" of the kmer
        else:
            #progression="forward"
            return self.feature_index[feature].rf_forward

    def projectFeature(self, cur_node, edge_data, kmer_side, orientation, leaving_feature, palindrome, nxt_node):
        to_queue=[] # used to process features with same instance key
        if (edge_data["leaving_position"]==self.ksize-1 and kmer_side!=1) or (edge_data["leaving_position"]==0 and kmer_side!=0):
            if not palindrome:
                logging.warning("logic problem. calculated leaving side does not match")
                raise Exception("LogicError")
        #project from leaving feature and orientation to what next feature should be next
        nxt_orientation=orientation
        flip=edge_data["flip"]
        if nxt_node.palindrome:#palindrome can't reliably use rf-edge info
            flip= orientation ^ 0 #xor. palindrome is always forward direction
        
        nxt_feature_info=self.projection_table[flip][orientation][kmer_side]
        nxt_feature=leaving_feature+nxt_feature_info["feature_adj"]
        
        if palindrome and nxt_node.bidirectional():
            #flip is uncertain
            k=self.ksize
            if nxt_feature > leaving_feature:
                if nxt_feature in nxt_node.features[0] or nxt_feature in nxt_node.assigned_features[0]:
                    nxt_orientation=0
                    nxt_position=1
                    nxt_target=nxt_feature
                elif (nxt_feature-(k-1)) in nxt_node.features[1] or nxt_feature-(k-1) in nxt_node.assigned_features[1]:
                    nxt_orientation=1
                    nxt_position=0
                    nxt_target=nxt_feature-(k-1)
            else:
                if (nxt_feature+(k-1)) in nxt_node.features[0] or nxt_feature+(k-1) in nxt_node.assigned_features[0]:
                    nxt_orientation = 0
                    nxt_position = 0
                    nxt_target=nxt_feature+(k-1)
                elif nxt_feature in nxt_node.features[1] or nxt_feature in nxt_node.assigned_features[1]:
                    nxt_orientation =1
                    nxt_position = 1
                    nxt_target=nxt_feature
                else:
                    raise Exception("LogicError")
            to_queue.append((nxt_position, nxt_orientation, nxt_target))
        else:
            if flip==1:
                nxt_orientation = not orientation
            #projection_table: flip true/false, orientation forward/reverse true/false, leaving_position right/left true/false
            #"nxt_position" "feature_adj"
            nxt_target=leaving_feature+nxt_feature_info["rhs_adj"]
            to_queue.append((nxt_feature_info['nxt_position'], nxt_orientation, nxt_target))

        #expand projection/target selection based on instance key 
        instances_pkg = self.anchor_instance_keys.get(self.feature_index[nxt_feature].instance_key, [None,[]])
        #Turning off prebundling logic for now because it causes problems
        if self.prebundle and cur_node.nodeID != instances_pkg[0]:
            instances_pkg[0]=cur_node.nodeID
            for other_instance in instances_pkg[1]:
                instance_info=None
                #its gotta be one end or the other
                if self.feature_index[other_instance].rf_ends[0][0] == nxt_node.nodeID:
                    instance_info = self.feature_index[other_instance].rf_ends[0]
                else:
                    instance_info = self.feature_index[other_instance].rf_ends[1]
                rf_id, rhs, direction = instance_info
                position = 1 #set to rhs
                if other_instance!=rhs: # if its on the lhs
                    position = 0
                to_queue.append((position, direction, rhs))
        return to_queue


    #kmer_side=0 is left side, kmer_side=1 is right
    #orientation = 0 is increasing, orientation =1 is decreasing (feature series progression relative to kmer orientation) e.g 1,2,3 or 3,2,1
    #if a guide is passed, it is a feature from the leaving position. find its pg_node,
    #use that in combination with the nxt_rf_id to see if a guide/cat should be passed
    def queueFeature(self, cur_node, kmer_side, orientation, leaving_feature, temp_self_queue, temp_reg_queue, node_bundles, up_node=None):
        nxt_rf_id = self.nextRFNode(kmer_side, orientation, leaving_feature)
        prev_queued=True #has the rfid EVER been queued on THIS traversal
        up_queue= up_node!=None and nxt_rf_id == up_node.nodeID
        #If there are no unassigned features in the nxt node is there any point in visiting? conflict detection etc.?
        if nxt_rf_id!=None and self.rf_node_index[nxt_rf_id].numFeatures() > 0 and self.rf_node_index[nxt_rf_id].numBins > self.minSeq:
            bundle_id=nxt_rf_id
            cur_rf_id = cur_node.nodeID

            if up_queue:
                bundle_id=-1
            if(not bundle_id in node_bundles):
                node_bundles[bundle_id]=[[set([]),set([])],[set([]),set([])]]
                prev_queued=False
            #is the rfid currently queued on this traversal
            currently_queued=len(node_bundles[bundle_id][0][0])+len(node_bundles[bundle_id][0][1])+len(node_bundles[bundle_id][1][0])+len(node_bundles[bundle_id][1][1]) > 0
            #here look up edge information to project next
            edge_data=self.rf_graph[cur_node.nodeID][nxt_rf_id]
            to_queue = self.projectFeature(cur_node, edge_data,kmer_side,orientation,leaving_feature, cur_node.palindrome, self.rf_node_index[nxt_rf_id])
            for nxt_position, nxt_direction, nxt_target in to_queue:
                #structure for node_queue and node_bundles
                if not currently_queued and not up_queue: # if its being passed up (-1) then no need to queue
                    currently_queued=True
                    leaving_pg_id=self.feature_index[leaving_feature].pg_assignment
                    pg_node_id=self.feature_index[leaving_feature].pg_assignment
                    nxt_guide=nxt_guide_cat=nxt_guide_side=None
                    if prev_queued and leaving_pg_id in self.non_anchor_guides and nxt_rf_id in self.non_anchor_guides[leaving_pg_id]: #if rfnode previously been queued and not currently then its a re-descent and you need a guide to appropriately assign features to pg-nodes
                        nxt_guide, nxt_guide_cat, nxt_guide_side = self.non_anchor_guides[pg_node_id][nxt_rf_id]
                        #guide_obj = self.non_anchor_guides[leaving_pg_id][nxt_rf_id]
                    else:#first time queueing rfnode. store non_anchor_guides for later
                        if not pg_node_id in self.non_anchor_guides:
                            self.non_anchor_guides[pg_node_id]={nxt_rf_id:(nxt_target,nxt_direction,nxt_position)}
                        else:
                            self.non_anchor_guides[pg_node_id][nxt_rf_id]=(nxt_target, nxt_direction, nxt_position)
                    #no existing targets so needs to be queued. if its prev_queued then it will be queued with guide. else guide=None
                    if nxt_rf_id == cur_node.nodeID: #self loop goes first. 
                        temp_self_queue.append((nxt_rf_id,[nxt_guide, nxt_guide_cat, nxt_guide_side]))
                    else:
                        temp_reg_queue.append((nxt_rf_id,[nxt_guide, nxt_guide_cat, nxt_guide_side]))
                #node bundles exist separate from queue but are cleared out when rfid is taken from the queue
                node_bundles[bundle_id][nxt_position][nxt_direction].add(nxt_target)
            return nxt_rf_id
        return None


    def num_features_pg_node(self, node_id):
        num_features=0
        for g in self.pg_graph.nodes[node_id]['features']:
            for c in self.pg_graph.nodes[node_id]['features'][g]:
                num_features+=len(self.pg_graph.nodes[node_id]['features'][g][c])
        return num_features


    def construct_pg_edge(self, prev_pg_id, cur_pg_id, genome_id, sequence_id, strand='+'):
            # Determine the unit based on Context
            context_key = genome_id if self.context == "genome" else sequence_id
            
            edge_data = self.pg_graph.get_edge_data(prev_pg_id, cur_pg_id, default=None)
            
            if edge_data is not None:
                # Build the NxN Similarity Matrix for the Context Unit
                existing_entities = edge_data["genomes"] if self.context == "genome" else edge_data["sequences"]
                
                for existing_key in existing_entities:
                    if existing_key != context_key: # Skip self-loops
                        self.similarity_matrix[context_key][existing_key] += 1
                        self.similarity_matrix[existing_key][context_key] += 1
                
                edge_data["genomes"].add(genome_id)
                edge_data["sequences"].add(sequence_id)
                edge_data.setdefault("strands", set()).add(strand) # <-- Store the consensus strand!
            else:
                self.pg_graph.add_edge(prev_pg_id, cur_pg_id, genomes={genome_id}, sequences={sequence_id}, strands={strand})



    def get_undirected_pg_graph(self):
        """
        Safely converts the directed PS-graph to an undirected graph for GEXF export.
        Merges bidirectional edges (like inversions) and unifies their attributes.
        """
        undirected = nx.Graph()
        undirected.add_nodes_from(self.pg_graph.nodes(data=True))
        
        num_genomes = float(len(self.replicon_map.keys()))
        total_contigs = float(sum(len(c) for c in self.replicon_map.values()))
        
        for u, v, d in self.pg_graph.edges(data=True):
            if undirected.has_edge(u, v):
                existing = undirected.edges[u, v]
                
                # Merge Genomes
                gen_set = set(existing.get('genomes', set())) | set(d.get('genomes', set()))
                gen_set.discard('')  # Remove empty strings
                existing['genomes'] = gen_set

                # Merge Sequences
                seq_set = set(existing.get('sequences', set())) | set(d.get('sequences', set()))
                seq_set.discard('')
                existing['sequences'] = seq_set
                                
                # Recalculate true combined weight
                if self.context == "contig":
                    existing['weight'] = len(seq_set) / total_contigs if total_contigs > 0 else 0.0
                else:
                    existing['weight'] = len(gen_set) / num_genomes if num_genomes > 0 else 0.0
                
                # Merge SV Flags (if either direction was an inversion/translocation, the undirected edge is too)
                edge_bool_flags = ['inter_contig_rearrangement', 'intra_contig_rearrangement', 'inverted_block', 'alt_path_junction', 'bridge_junction', 'breakpoint_junction', 'repeat_fragmentation_junction', 'repeat_ambiguity_detour', 'is_scaffold_path', 'alternative_path', 'translocation_bridge', 'is_superbubble']
                for flag in edge_bool_flags:
                    existing[flag] = existing.get(flag, False) or d.get(flag, False)
                for set_attr in ('superbubble_id', 'alt_path_event_id', 'bridge_event_id', 'scaffold_event_id', 'strands'):
                    if set_attr in existing or set_attr in d:
                        s_ex = existing.get(set_attr, set())
                        if not isinstance(s_ex, set):
                            s_ex = {s_ex} if s_ex is not None else set()
                        s_d = d.get(set_attr, set())
                        if not isinstance(s_d, set):
                            s_d = {s_d} if s_d is not None else set()
                        existing[set_attr] = s_ex | s_d
                for csv_attr in ('scaffold_entities', 'sv_entities'):
                    if csv_attr in existing or csv_attr in d:
                        c_ex = set(str(existing.get(csv_attr, '')).split(',')) - {''}
                        c_d = set(str(d.get(csv_attr, '')).split(',')) - {''}
                        if c_ex or c_d:
                            existing[csv_attr] = ','.join(sorted(c_ex | c_d))
                existing['flow_targets'] = set(existing.get('flow_targets', set())) | {str(v)}
                
            else:
                # Add new edge (make a copy of the dictionary to avoid mutating original)
                attr_dict = {k: set(v) if isinstance(v, set) else v for k, v in d.items()}
                attr_dict['flow_targets'] = {str(v)}
                undirected.add_edge(u, v, **attr_dict)
                
        return undirected

    def build_decoupled_layout_graph(self, full_graph, max_local_hops=12):
        """
        Constructs a temporary spring-decoupled layout copy of `full_graph` for `gexf_layout.jar`
        (Yifan Hu Multilevel + ForceAtlas2):
          1. Assigns each `Replicon Bridge` component to its highest-support Home Major Block,
             detaches secondary Major Block attachments, and splices temporary virtual continuity
             edges across detached flanking anchors so circular replicon backbones stay closed.
          2. Decouples long-range (> `max_local_hops`) intra-block short-circuit chords
             (rearrangement jumps, breakpoint junctions, dispersed repeat detours) while
             protecting connectivity via a Maximum-Weight Backbone Spanning Forest.
          3. Gently boosts consensus non-bubble backbone edge weights relative to bubble branches
             for ForceAtlas2 local spacing polish without compressing local neighborhoods.
        Returns `(layout_graph, num_cross_removed, num_chords_removed, num_virtual_splices)`.
        """
        is_directed = full_graph.is_directed()
        layout_g = nx.DiGraph() if is_directed else nx.Graph()
        for n, d in full_graph.nodes(data=True):
            layout_g.add_node(n, **dict(d))

        def parse_csv(val):
            if not val or val in ("None", "False", "false", "0"):
                return set()
            if isinstance(val, (set, list, tuple)):
                return {str(x).strip() for x in val if str(x).strip()}
            return {x.strip() for x in str(val).split(",") if x.strip()}

        short_circuit_flags = (
            "inter_contig_rearrangement",
            "intra_contig_rearrangement",
            "bridge_junction",
            "translocation_bridge",
            "breakpoint_junction",
            "repeat_ambiguity_detour",
            "repeat_fragmentation_junction",
        )

        node_block = {
            n: str(d.get("block", "Fragment")).strip() or "Fragment"
            for n, d in full_graph.nodes(data=True)
        }
        block_sizes = collections.Counter(node_block.values())

        edge_records = []
        adj_all = collections.defaultdict(list)
        for idx_e, (u, v, d) in enumerate(full_graph.edges(data=True)):
            w = float(d.get("weight", 1.0) or 0.0)
            seqs = parse_csv(d.get("sequences", ""))
            is_sc = any(str(d.get(k, "")).lower() == "true" for k in short_circuit_flags)
            rec = {
                "idx": idx_e,
                "u": u,
                "v": v,
                "weight": w,
                "seqs": seqs,
                "is_sc": is_sc,
                "attr": dict(d),
            }
            edge_records.append(rec)
            adj_all[u].append((v, rec))
            adj_all[v].append((u, rec))

        # 1. Assign any non-Major-Block components (Replicon Bridge, Mobile Cassette, etc.) that touch Major Blocks
        #    to a single Home Major Block + splice virtual continuity edges, guaranteeing strict inter-block decoupling
        rb_nodes = {n for n, b in node_block.items() if not b.startswith("Block_")}
        rb_visited = set()
        rb_home_block = {}
        removed_indices = set()
        virtual_splices = []

        for start_rb in sorted(rb_nodes, key=str):
            if start_rb in rb_visited:
                continue
            comp = set()
            q = collections.deque([start_rb])
            rb_visited.add(start_rb)
            while q:
                cur = q.popleft()
                comp.add(cur)
                for nbr, _ in adj_all[cur]:
                    if nbr in rb_nodes and nbr not in rb_visited:
                        rb_visited.add(nbr)
                        q.append(nbr)

            blk_support = collections.defaultdict(float)
            blk_flanks = collections.defaultdict(lambda: collections.defaultdict(set))
            for cn in comp:
                for nbr, rec in adj_all[cn]:
                    if nbr in comp:
                        continue
                    nblk = node_block.get(nbr, "")
                    if nblk.startswith("Block_"):
                        blk_support[nblk] += rec["weight"]
                        blk_flanks[nblk][nbr].update(rec["seqs"])

            if not blk_support:
                continue

            home_blk = max(blk_support.keys(), key=lambda b: (blk_support[b], block_sizes[b], b))
            for cn in comp:
                rb_home_block[cn] = home_blk

            for oblk, flank_map in blk_flanks.items():
                if oblk == home_blk:
                    continue
                for cn in comp:
                    for nbr, rec in adj_all[cn]:
                        if node_block.get(nbr) == oblk:
                            removed_indices.add(rec["idx"])

                flank_nodes = sorted(flank_map.keys(), key=str)
                if len(flank_nodes) >= 2:
                    pairs = []
                    for i in range(len(flank_nodes)):
                        for j in range(i + 1, len(flank_nodes)):
                            u_f, v_f = flank_nodes[i], flank_nodes[j]
                            shared = len(flank_map[u_f] & flank_map[v_f])
                            if shared > 0:
                                pairs.append((shared, str(u_f), str(v_f), u_f, v_f))
                    pairs.sort(reverse=True)
                    uf_flank = {fn: fn for fn in flank_nodes}

                    def find_flank(x):
                        while uf_flank[x] != x:
                            uf_flank[x] = uf_flank[uf_flank[x]]
                            x = uf_flank[x]
                        return x

                    for shared, _, _, u_f, v_f in pairs:
                        ru, rv = find_flank(u_f), find_flank(v_f)
                        if ru != rv:
                            uf_flank[ru] = rv
                            virtual_splices.append((u_f, v_f))

        def eff_block(nid):
            return rb_home_block.get(nid, node_block.get(nid, "Fragment"))

        for rec in edge_records:
            if rec["idx"] in removed_indices:
                continue
            bu = eff_block(rec["u"])
            bv = eff_block(rec["v"])
            if bu.startswith("Block_") and bv.startswith("Block_") and bu != bv:
                removed_indices.add(rec["idx"])

        num_cross_removed = len(removed_indices)

        # 2. Intra-block long-range (> max_local_hops) short-circuit chord decoupling
        remaining = [rec for rec in edge_records if rec["idx"] not in removed_indices]
        parent = {n: n for n in full_graph.nodes()}

        def find_node(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        backbone_adj = collections.defaultdict(set)
        for u_s, v_s in virtual_splices:
            ru, rv = find_node(u_s), find_node(v_s)
            if ru != rv:
                parent[ru] = rv
            backbone_adj[u_s].add(v_s)
            backbone_adj[v_s].add(u_s)

        sorted_mst = sorted(remaining, key=lambda r: (0 if r["is_sc"] else 1, r["weight"]), reverse=True)
        candidate_chords = []
        for rec in sorted_mst:
            ru, rv = find_node(rec["u"]), find_node(rec["v"])
            if ru != rv:
                parent[ru] = rv
                backbone_adj[rec["u"]].add(rec["v"])
                backbone_adj[rec["v"]].add(rec["u"])
            elif rec["is_sc"]:
                candidate_chords.append(rec)
            else:
                backbone_adj[rec["u"]].add(rec["v"])
                backbone_adj[rec["v"]].add(rec["u"])

        def within_hops(src, dst, limit_hops):
            if src == dst:
                return True
            seen = {src}
            q = collections.deque([(src, 0)])
            while q:
                cur, dist = q.popleft()
                if dist >= limit_hops:
                    continue
                for nb in backbone_adj[cur]:
                    if nb == dst:
                        return True
                    if nb not in seen:
                        seen.add(nb)
                        q.append((nb, dist + 1))
            return False

        num_chords_removed = 0
        for rec in candidate_chords:
            if not within_hops(rec["u"], rec["v"], max_local_hops):
                removed_indices.add(rec["idx"])
                num_chords_removed += 1
            else:
                backbone_adj[rec["u"]].add(rec["v"])
                backbone_adj[rec["v"]].add(rec["u"])

        # 3. Populate layout_g keeping backbone edge weights in native (0, 1.0] scale so YifanHu / ForceAtlas2
        #    do not over-compress large replicons, while gently softening bubble/short-circuit branch tension
        for rec in edge_records:
            if rec["idx"] in removed_indices:
                continue
            ed = dict(rec["attr"])
            w = rec["weight"]
            is_bubble = (
                str(ed.get("is_superbubble", "")).lower() == "true"
                or str(ed.get("alternative_path", "")).lower() == "true"
            )
            ed["weight"] = max(0.05, min(1.0, w)) if (not is_bubble and not rec["is_sc"]) else max(0.05, min(1.0, 0.45 * w))
            layout_g.add_edge(rec["u"], rec["v"], **ed)

        for u_s, v_s in virtual_splices:
            if not layout_g.has_edge(u_s, v_s):
                layout_g.add_edge(u_s, v_s, weight=1.0)

        return layout_g, num_cross_removed, num_chords_removed, len(virtual_splices)

    def detect_effective_cpus(self):
        candidates = []
        for env_key in ("P3_ALLOCATED_CPU", "SLURM_CPUS_PER_TASK", "OMP_NUM_THREADS"):
            val = os.environ.get(env_key, "").strip()
            if val.isdigit() and int(val) >= 1:
                candidates.append(int(val))
        if hasattr(os, "sched_getaffinity"):
            try:
                aff = len(os.sched_getaffinity(0))
                if aff >= 1:
                    candidates.append(aff)
            except OSError:
                pass
        try:
            if os.path.exists("/sys/fs/cgroup/cpu.max"):
                with open("/sys/fs/cgroup/cpu.max") as cf:
                    parts = cf.read().strip().split()
                    if len(parts) >= 2 and parts[0] != "max":
                        quota, period = int(parts[0]), int(parts[1])
                        if quota > 0 and period > 0:
                            candidates.append(max(1, quota // period))
            elif os.path.exists("/sys/fs/cgroup/cpu/cpu.cfs_quota_us") and os.path.exists("/sys/fs/cgroup/cpu/cpu.cfs_period_us"):
                with open("/sys/fs/cgroup/cpu/cpu.cfs_quota_us") as qf, open("/sys/fs/cgroup/cpu/cpu.cfs_period_us") as pf:
                    quota, period = int(qf.read().strip()), int(pf.read().strip())
                    if quota > 0 and period > 0:
                        candidates.append(max(1, quota // period))
        except (OSError, ValueError):
            pass
        sys_cpus = os.cpu_count() or 2
        candidates.append(sys_cpus)
        return max(1, min(candidates))

    def run_decoupled_component_layouts(self, full_graph, layout_graph, full_raw_gexf_str, layout_cmd):
        """
        Runs Gephi layout (`gexf_layout.jar`) independently on each decoupled major replicon component
        (in parallel) and in a single separate batch for small unplaced Fragment components.
        Each major replicon receives unhindered multilevel coarsening, 100% of its own Barnes-Hut quadtree
        resolution, and centered ForceAtlas2 gravity; median edge lengths are then normalized across batches
        before Procrustes orientation and silhouette contour packing.
        """
        undir_layout = layout_graph.to_undirected() if layout_graph.is_directed() else layout_graph
        all_comps = sorted(
            [list(c) for c in nx.connected_components(undir_layout) if len(c) > 0],
            key=lambda c: (-len(c), min(str(x) for x in c)),
        )
        total_nodes = sum(len(c) for c in all_comps)
        if total_nodes == 0:
            return full_raw_gexf_str

        major_thresh = max(35, int(0.03 * total_nodes)) if (total_nodes >= 30 and len(all_comps) >= 2) else 0
        if major_thresh > 0:
            major_comps = [c for c in all_comps if len(c) >= major_thresh]
            if not major_comps:
                major_comps = [all_comps[0]]
        else:
            major_comps = [ [n for c in all_comps for n in c] ]

        major_node_sets = [set(c) for c in major_comps]
        major_union = set().union(*major_node_sets) if major_node_sets else set()

        frag_comps = []
        singleton_nodes = []
        if major_thresh > 0:
            for c in all_comps:
                if c[0] in major_union:
                    continue
                if len(c) == 1:
                    singleton_nodes.append(c[0])
                else:
                    frag_comps.append(c)

        batches = []
        for idx_m, m_comp in enumerate(major_comps):
            batches.append((f"replicon_{idx_m + 1}", set(m_comp), [m_comp]))
        if frag_comps:
            frag_union = set().union(*(set(fc) for fc in frag_comps))
            batches.append(("fragments", frag_union, frag_comps))

        def build_minimal_subgexf(node_subset):
            sub_g = nx.DiGraph() if layout_graph.is_directed() else nx.Graph()
            for n in node_subset:
                sub_g.add_node(str(n))
            for u, v, d in layout_graph.edges(data=True):
                if u in node_subset and v in node_subset:
                    w_val = float(d.get("weight", 1.0) or 0.05)
                    sub_g.add_edge(str(u), str(v), weight=max(0.05, w_val))
            buf = io.BytesIO()
            nx.readwrite.write_gexf(sub_g, buf)
            return buf.getvalue().decode("utf-8")

        eff_cpus = self.detect_effective_cpus()
        max_workers = min(3, max(1, len(batches)), max(1, eff_cpus // 3))
        jvm_threads = max(1, min(4, eff_cpus // max_workers))
        batch_layout_cmd = list(layout_cmd)
        if batch_layout_cmd and os.path.basename(batch_layout_cmd[0]).startswith("java"):
            batch_layout_cmd = [batch_layout_cmd[0], f"-Dpanaconda.threads={jvm_threads}"] + batch_layout_cmd[1:]

        def run_single_batch(batch_tuple):
            b_name, b_nodes, b_comp_list = batch_tuple
            sub_xml = build_minimal_subgexf(b_nodes)
            p = Popen(batch_layout_cmd, stdout=PIPE, stdin=PIPE, stderr=PIPE, text=True)
            out_xml, err_txt = p.communicate(input=sub_xml)
            return b_name, b_nodes, b_comp_list, p.returncode, out_xml, err_txt

        logging.warning(
            f"Per-Component Decoupled Layout: Running {len(batches)} independent Gephi layout batch(es) "
            f"({len(major_comps)} major replicon(s)"
            + (f" + 1 fragment batch of {len(frag_comps)} subgraphs" if frag_comps else "")
            + f", {len(singleton_nodes)} singleton(s); workers={max_workers}, threads/jvm={jvm_threads}, cpus={eff_cpus})."
        )

        if max_workers > 1:
            with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
                results = list(pool.map(run_single_batch, batches))
        else:
            results = [run_single_batch(b) for b in batches]

        combined_pos = {}
        combined_viz = {}
        batch_records = []

        for b_name, b_nodes, b_comp_list, rc, out_xml, err_txt in results:
            if err_txt and err_txt.strip():
                logging.info(f"--- Layout STDERR [{b_name}] ---\n{err_txt.strip()}\n-------------------------------")
            if rc != 0 or not out_xml:
                logging.error(f"Layout batch [{b_name}] failed (rc={rc}); falling back to un-laid-out full graph.")
                return None

            b_root = ET.fromstring(out_xml)
            m_ns = re.match(r"^\{([^}]+)\}", b_root.tag)
            b_gns = m_ns.group(1) if m_ns else "http://www.gexf.net/1.2draft"
            b_vns = "http://www.gexf.net/1.2draft/viz"
            b_ns_map = {"g": b_gns, "viz": b_vns}

            b_pos = {}
            for n_el in b_root.findall(".//g:node", b_ns_map):
                nid = str(n_el.attrib["id"])
                pos_el = n_el.find("viz:position", b_ns_map)
                if pos_el is not None:
                    b_pos[nid] = [
                        float(pos_el.attrib.get("x", "0.0")),
                        float(pos_el.attrib.get("y", "0.0")),
                        float(pos_el.attrib.get("z", "0.0")),
                    ]
                sz_el = n_el.find("viz:size", b_ns_map)
                col_el = n_el.find("viz:color", b_ns_map)
                sz_val = sz_el.attrib.get("value", "10.0") if sz_el is not None else "10.0"
                if col_el is not None:
                    rgb_val = (col_el.attrib.get("r", "153"), col_el.attrib.get("g", "153"), col_el.attrib.get("b", "153"))
                else:
                    rgb_val = ("153", "153", "153")
                combined_viz[nid] = (sz_val, rgb_val)

            elens = []
            for u, v in layout_graph.edges():
                if u in b_nodes and v in b_nodes:
                    su, sv = str(u), str(v)
                    if su in b_pos and sv in b_pos:
                        d_len = math.hypot(b_pos[su][0] - b_pos[sv][0], b_pos[su][1] - b_pos[sv][1])
                        if d_len > 1e-4:
                            elens.append(d_len)
            elens.sort()
            med_elen = elens[len(elens) // 2] if elens else None
            batch_records.append((b_name, b_comp_list, b_pos, med_elen))

        # Normalize edge-length scale across batches so node-to-node density matches the primary replicon,
        # while clamping shrink factors so post-scaling never re-introduces node disc occlusion (< 21.5).
        def subcomp_min_pair_dist(c_ids, pos_map):
            if len(c_ids) <= 1:
                return None
            cell = 45.0
            grid = {}
            for idx_pt, sid in enumerate(c_ids):
                x, y = pos_map[sid][0], pos_map[sid][1]
                gx, gy = int(math.floor(x / cell)), int(math.floor(y / cell))
                grid.setdefault((gx, gy), []).append((idx_pt, x, y))
            min_d = None
            for (gx, gy), bucket in grid.items():
                for dx in (-1, 0, 1):
                    for dy in (-1, 0, 1):
                        other = grid.get((gx + dx, gy + dy), ())
                        for i1, x1, y1 in bucket:
                            for i2, x2, y2 in other:
                                if i2 <= i1:
                                    continue
                                d = math.hypot(x1 - x2, y1 - y2)
                                if d > 1e-6 and (min_d is None or d < min_d):
                                    min_d = d
            return min_d

        ref_elen = batch_records[0][3] if batch_records else None
        for idx_b, (b_name, b_comp_list, b_pos, med_elen) in enumerate(batch_records):
            base_scale = 1.0
            if idx_b > 0 and ref_elen and ref_elen > 1e-3 and med_elen and med_elen > 1e-3:
                base_scale = max(0.25, min(4.0, ref_elen / med_elen))
            if abs(base_scale - 1.0) > 1e-3:
                for sub_c in b_comp_list:
                    c_strs = [str(n) for n in sub_c if str(n) in b_pos]
                    if not c_strs:
                        continue
                    eff_scale = base_scale
                    if eff_scale < 1.0:
                        min_d = subcomp_min_pair_dist(c_strs, b_pos)
                        if min_d and min_d > 1e-3:
                            eff_scale = max(eff_scale, min(1.0, 21.5 / min_d))
                    if abs(eff_scale - 1.0) > 1e-3:
                        cx = sum(b_pos[s][0] for s in c_strs) / len(c_strs)
                        cy = sum(b_pos[s][1] for s in c_strs) / len(c_strs)
                        for s in c_strs:
                            b_pos[s][0] = cx + (b_pos[s][0] - cx) * eff_scale
                            b_pos[s][1] = cy + (b_pos[s][1] - cy) * eff_scale
            combined_pos.update(b_pos)

        for sn in singleton_nodes:
            sid = str(sn)
            combined_pos[sid] = [0.0, 0.0, 0.0]
            combined_viz.setdefault(sid, ("10.0", ("153", "153", "153")))

        return self.reconcile_decoupled_layout_gexf(
            full_graph,
            layout_graph,
            full_raw_gexf_str,
            precomputed_raw_pos=combined_pos,
            precomputed_viz=combined_viz,
        )

    def reconcile_decoupled_layout_gexf(self, full_graph, layout_graph, laid_out_gexf_str, precomputed_raw_pos=None, precomputed_viz=None):
        """
        Transfers Yifan Hu Multilevel + ForceAtlas2 coordinates from `laid_out_gexf_str` (or
        `precomputed_raw_pos` from per-component decoupled layouts) onto the complete intact `full_graph`:
          1. Separates decoupled major replicon components into a clean non-overlapping layout.
          2. Applies closed-form 2D Orthogonal Procrustes (rigid rotation + reflection) per
             major replicon component around its centroid so cross-replicon attachment points
             face each other directly across the inter-replicon channel, followed by scanline contour nesting.
          3. Docks small unplaced Fragment components neatly below the major replicons.
          4. Restores 100% of `full_graph`'s original edges, weights, and attributes while
             removing any temporary virtual continuity splice edges.
        """
        root = ET.fromstring(laid_out_gexf_str)
        m_root_ns = re.match(r"^\{([^}]+)\}", root.tag)
        gexf_ns = m_root_ns.group(1) if m_root_ns else "http://www.gexf.net/1.2draft"
        viz_ns = "http://www.gexf.net/1.2draft/viz"
        ET.register_namespace("", gexf_ns)
        ET.register_namespace("viz", viz_ns)
        ET.register_namespace("xsi", "http://www.w3.org/2001/XMLSchema-instance")
        ns = {"g": gexf_ns, "viz": viz_ns}

        if precomputed_raw_pos is not None:
            raw_pos = {str(k): list(v) for k, v in precomputed_raw_pos.items()}
        else:
            raw_pos = {}
            for n_el in root.findall(".//g:node", ns):
                nid = str(n_el.attrib["id"])
                pos_el = n_el.find("viz:position", ns)
                if pos_el is not None:
                    raw_pos[nid] = [
                        float(pos_el.attrib.get("x", "0.0")),
                        float(pos_el.attrib.get("y", "0.0")),
                        float(pos_el.attrib.get("z", "0.0")),
                    ]

        if not raw_pos:
            return laid_out_gexf_str

        # Connected components in the decoupled layout_graph
        undir_layout = layout_graph.to_undirected() if layout_graph.is_directed() else layout_graph
        comps = []
        comp_of = {}
        for comp_set in nx.connected_components(undir_layout):
            c_list = [str(n) for n in comp_set if str(n) in raw_pos]
            if not c_list:
                continue
            cid = len(comps)
            for nid in c_list:
                comp_of[nid] = cid
            comps.append(c_list)

        aligned_pos = {k: list(v) for k, v in raw_pos.items()}
        total_nodes = len(raw_pos)

        if total_nodes >= 30 and len(comps) >= 2:
            major_thresh = max(35, int(0.03 * total_nodes))
            major_cids = sorted(
                [cid for cid, cn in enumerate(comps) if len(cn) >= major_thresh],
                key=lambda c: (-len(comps[c]), c),
            )
            if not major_cids:
                largest_cid = max(range(len(comps)), key=lambda c: len(comps[c]))
                major_cids = [largest_cid]
            major_set = set(major_cids)
            frag_cids = sorted(
                [cid for cid in range(len(comps)) if cid not in major_set],
                key=lambda c: (-len(comps[c]), c),
            )

            comp_center = {}
            comp_radius = {}
            comp_span = {}
            for cid, cn in enumerate(comps):
                xs = sorted(raw_pos[n][0] for n in cn)
                ys = sorted(raw_pos[n][1] for n in cn)
                cx = sum(xs) / len(xs)
                cy = sum(ys) / len(ys)
                comp_center[cid] = [cx, cy]
                rads = sorted(math.hypot(raw_pos[n][0] - cx, raw_pos[n][1] - cy) for n in cn)
                comp_radius[cid] = max(60.0, rads[min(len(rads) - 1, int(len(rads) * 0.99))] if rads else 60.0)
                q01_x, q99_x = xs[int(0.01 * (len(xs) - 1))], xs[int(0.99 * (len(xs) - 1))]
                q01_y, q99_y = ys[int(0.01 * (len(ys) - 1))], ys[int(0.99 * (len(ys) - 1))]
                comp_span[cid] = max(120.0, 0.5 * ((q99_x - q01_x) + (q99_y - q01_y)))

            # 1. Initial grid placement of major replicon components along target axes for Procrustes orientation
            target_center = {}
            num_major = len(major_cids)
            ncols = 1 if num_major == 1 else (2 if num_major == 2 else int(math.ceil(math.sqrt(num_major))))
            nrows = int(math.ceil(float(num_major) / ncols))
            if num_major == 1:
                target_center[major_cids[0]] = [0.0, 0.0]
            else:
                col_max_r = [0.0] * ncols
                row_max_r = [0.0] * nrows
                for idx_m, cid in enumerate(major_cids):
                    r_idx, c_idx = divmod(idx_m, ncols)
                    col_max_r[c_idx] = max(col_max_r[c_idx], comp_radius[cid])
                    row_max_r[r_idx] = max(row_max_r[r_idx], comp_radius[cid])
                init_gap = max(200.0, 0.06 * max(comp_radius[c] for c in major_cids))
                col_x = [0.0] * ncols
                for c_idx in range(1, ncols):
                    col_x[c_idx] = col_x[c_idx - 1] + col_max_r[c_idx - 1] + init_gap + col_max_r[c_idx]
                row_y = [0.0] * nrows
                for r_idx in range(1, nrows):
                    row_y[r_idx] = row_y[r_idx - 1] - (row_max_r[r_idx - 1] + init_gap + row_max_r[r_idx])
                for idx_m, cid in enumerate(major_cids):
                    r_idx, c_idx = divmod(idx_m, ncols)
                    target_center[cid] = [col_x[c_idx], row_y[r_idx]]

            for cid in major_cids:
                dx = target_center[cid][0] - comp_center[cid][0]
                dy = target_center[cid][1] - comp_center[cid][1]
                for nid in comps[cid]:
                    aligned_pos[nid][0] += dx
                    aligned_pos[nid][1] += dy
                comp_center[cid] = list(target_center[cid])

            # 2. Closed-form 2D Orthogonal Procrustes rotation + reflection per major component
            cross_comp_edges = []
            for u, v, d in full_graph.edges(data=True):
                su, sv = str(u), str(v)
                cu, cv = comp_of.get(su), comp_of.get(sv)
                if cu is not None and cv is not None and cu != cv and cu in major_set and cv in major_set:
                    cross_comp_edges.append((su, sv, max(0.1, float(d.get("weight", 1.0) or 0.1))))

            anchored_major = set()
            if num_major >= 2 and cross_comp_edges:
                for _ in range(5):
                    for cid in major_cids:
                        cx, cy = comp_center[cid]
                        anchors = []
                        for su, sv, w in cross_comp_edges:
                            cu, cv = comp_of[su], comp_of[sv]
                            if cu == cid:
                                anchors.append((
                                    aligned_pos[su][0] - cx,
                                    aligned_pos[su][1] - cy,
                                    aligned_pos[sv][0] - cx,
                                    aligned_pos[sv][1] - cy,
                                    w,
                                ))
                            elif cv == cid:
                                anchors.append((
                                    aligned_pos[sv][0] - cx,
                                    aligned_pos[sv][1] - cy,
                                    aligned_pos[su][0] - cx,
                                    aligned_pos[su][1] - cy,
                                    w,
                                ))
                        if not anchors:
                            continue
                        anchored_major.add(cid)
                        best_score = -1e30
                        best_mirror = 1
                        best_theta = 0.0
                        for mirror in (1, -1):
                            a_sum = sum(w * (lx * tx + (mirror * ly) * ty) for lx, ly, tx, ty, w in anchors)
                            b_sum = sum(w * (-(mirror * ly) * tx + lx * ty) for lx, ly, tx, ty, w in anchors)
                            theta = math.atan2(b_sum, a_sum)
                            score = a_sum * math.cos(theta) + b_sum * math.sin(theta)
                            if score > best_score:
                                best_score = score
                                best_mirror = mirror
                                best_theta = theta
                        cos_t = math.cos(best_theta)
                        sin_t = math.sin(best_theta)
                        for nid in comps[cid]:
                            lx = aligned_pos[nid][0] - cx
                            ly = best_mirror * (aligned_pos[nid][1] - cy)
                            aligned_pos[nid][0] = cx + cos_t * lx - sin_t * ly
                            aligned_pos[nid][1] = cy + sin_t * lx + cos_t * ly

            # Orient any un-anchored side-by-side major replicon with its principal axis vertical for compact nesting
            if num_major >= 2:
                for cid in major_cids:
                    if cid in anchored_major or len(comps[cid]) < 10:
                        continue
                    cx, cy = comp_center[cid]
                    sxx = sum((aligned_pos[n][0] - cx) ** 2 for n in comps[cid])
                    syy = sum((aligned_pos[n][1] - cy) ** 2 for n in comps[cid])
                    sxy = sum((aligned_pos[n][0] - cx) * (aligned_pos[n][1] - cy) for n in comps[cid])
                    pca_angle = 0.5 * math.atan2(2.0 * sxy, sxx - syy)
                    rot_to_vert = (0.5 * math.pi) - pca_angle
                    cos_v, sin_v = math.cos(rot_to_vert), math.sin(rot_to_vert)
                    for nid in comps[cid]:
                        lx = aligned_pos[nid][0] - cx
                        ly = aligned_pos[nid][1] - cy
                        aligned_pos[nid][0] = cx + cos_v * lx - sin_v * ly
                        aligned_pos[nid][1] = cy + sin_v * lx + cos_v * ly

            # 2b. Post-rotation silhouette contour nesting: close empty bounding-circle air across Y/X scanline bands
            if num_major >= 2:
                sorted_spans = sorted(comp_span[c] for c in major_cids)
                ref_span = sorted_spans[len(sorted_spans) // 2]
                channel_margin = max(180.0, 0.055 * ref_span)
                band_size = max(60.0, 0.45 * channel_margin)

                def horizontal_contour_dx(left_nids, right_nids):
                    left_bins = {}
                    for ln in left_nids:
                        b = int(math.floor(aligned_pos[ln][1] / band_size))
                        xv = aligned_pos[ln][0]
                        if b not in left_bins or xv > left_bins[b]:
                            left_bins[b] = xv
                    req_dx = None
                    for rn in right_nids:
                        rx, ry = aligned_pos[rn][0], aligned_pos[rn][1]
                        b = int(math.floor(ry / band_size))
                        nbr_max = None
                        for nb in (b - 1, b, b + 1):
                            if nb in left_bins:
                                v = left_bins[nb]
                                if nbr_max is None or v > nbr_max:
                                    nbr_max = v
                        if nbr_max is not None:
                            cand = (nbr_max + channel_margin) - rx
                            if req_dx is None or cand > req_dx:
                                req_dx = cand
                    if req_dx is None:
                        max_lx = max(aligned_pos[n][0] for n in left_nids)
                        min_rx = min(aligned_pos[n][0] for n in right_nids)
                        req_dx = (max_lx + channel_margin) - min_rx
                    return req_dx

                def vertical_contour_dy(upper_nids, lower_nids):
                    upper_bins = {}
                    for un in upper_nids:
                        b = int(math.floor(aligned_pos[un][0] / band_size))
                        yv = aligned_pos[un][1]
                        if b not in upper_bins or yv < upper_bins[b]:
                            upper_bins[b] = yv
                    req_dy = None
                    for ln in lower_nids:
                        lx, ly = aligned_pos[ln][0], aligned_pos[ln][1]
                        b = int(math.floor(lx / band_size))
                        nbr_min = None
                        for nb in (b - 1, b, b + 1):
                            if nb in upper_bins:
                                v = upper_bins[nb]
                                if nbr_min is None or v < nbr_min:
                                    nbr_min = v
                        if nbr_min is not None:
                            # Require ly + dy <= nbr_min - channel_margin => dy <= (nbr_min - channel_margin) - ly
                            cand = (nbr_min - channel_margin) - ly
                            if req_dy is None or cand < req_dy:
                                req_dy = cand
                    if req_dy is None:
                        min_uy = min(aligned_pos[n][1] for n in upper_nids)
                        max_ly = max(aligned_pos[n][1] for n in lower_nids)
                        req_dy = (min_uy - channel_margin) - max_ly
                    return req_dy

                grid_rows = []
                for r_idx in range(nrows):
                    row_cids = [
                        major_cids[r_idx * ncols + c_idx]
                        for c_idx in range(ncols)
                        if (r_idx * ncols + c_idx) < num_major
                    ]
                    if not row_cids:
                        continue
                    # Reset row vertical centroids to y = 0 before horizontal nesting within the row
                    for cid in row_cids:
                        cy_now = sum(aligned_pos[n][1] for n in comps[cid]) / len(comps[cid])
                        for nid in comps[cid]:
                            aligned_pos[nid][1] -= cy_now
                        comp_center[cid][1] = 0.0
                    first_cx = sum(aligned_pos[n][0] for n in comps[row_cids[0]]) / len(comps[row_cids[0]])
                    for nid in comps[row_cids[0]]:
                        aligned_pos[nid][0] -= first_cx
                    comp_center[row_cids[0]][0] = 0.0

                    accum_row_nodes = list(comps[row_cids[0]])
                    for cid in row_cids[1:]:
                        dx_nest = horizontal_contour_dx(accum_row_nodes, comps[cid])
                        for nid in comps[cid]:
                            aligned_pos[nid][0] += dx_nest
                        comp_center[cid][0] += dx_nest
                        accum_row_nodes.extend(comps[cid])
                    grid_rows.append((row_cids, accum_row_nodes))

                if len(grid_rows) >= 2:
                    # Center each row horizontally around row 0's midpoint and nest vertically
                    r0_xs = [aligned_pos[n][0] for n in grid_rows[0][1]]
                    r0_mid_x = 0.5 * (min(r0_xs) + max(r0_xs))
                    accum_upper_nodes = list(grid_rows[0][1])
                    for row_cids, row_nodes in grid_rows[1:]:
                        r_xs = [aligned_pos[n][0] for n in row_nodes]
                        dx_align = r0_mid_x - 0.5 * (min(r_xs) + max(r_xs))
                        for nid in row_nodes:
                            aligned_pos[nid][0] += dx_align
                        dy_nest = vertical_contour_dy(accum_upper_nodes, row_nodes)
                        for nid in row_nodes:
                            aligned_pos[nid][1] += dy_nest
                        for cid in row_cids:
                            comp_center[cid][0] += dx_align
                            comp_center[cid][1] += dy_nest
                        accum_upper_nodes.extend(row_nodes)

            # 3. Dock small unplaced Fragment components in compact tight-AABB shelves below the major replicons
            if frag_cids:
                span_x_min = min(aligned_pos[n][0] for cid in major_cids for n in comps[cid])
                span_x_max = max(aligned_pos[n][0] for cid in major_cids for n in comps[cid])
                span_y_min = min(aligned_pos[n][1] for cid in major_cids for n in comps[cid])
                span_y_max = max(aligned_pos[n][1] for cid in major_cids for n in comps[cid])
                major_w = max(1500.0, span_x_max - span_x_min)
                major_h = max(1500.0, span_y_max - span_y_min)

                frag_boxes = []
                for cid in frag_cids:
                    fxs = [raw_pos[n][0] for n in comps[cid]]
                    fys = [raw_pos[n][1] for n in comps[cid]]
                    xmin_f, xmax_f = min(fxs), max(fxs)
                    ymin_f, ymax_f = min(fys), max(fys)
                    frag_boxes.append((
                        max(15.0, ymax_f - ymin_f),
                        max(15.0, xmax_f - xmin_f),
                        cid,
                        xmin_f,
                        ymax_f,
                    ))
                # Sort tallest shelves first so multi-hundred fragment draft strips pack uniformly
                frag_boxes.sort(key=lambda item: (-item[0], -item[1], item[2]))

                top_gap = max(160.0, 0.045 * major_h)
                pad_x = max(35.0, 0.008 * major_w)
                pad_y = max(35.0, 0.008 * major_h)
                cur_x = span_x_min
                cur_top_y = span_y_min - top_gap
                shelf_h = 0.0

                for fh, fw, cid, xmin_f, ymax_f in frag_boxes:
                    if cur_x > span_x_min and (cur_x + fw) > (span_x_min + major_w):
                        cur_x = span_x_min
                        cur_top_y -= (shelf_h + pad_y)
                        shelf_h = 0.0
                    dx = cur_x - xmin_f
                    dy = cur_top_y - ymax_f
                    for nid in comps[cid]:
                        aligned_pos[nid][0] = raw_pos[nid][0] + dx
                        aligned_pos[nid][1] = raw_pos[nid][1] + dy
                    cur_x += fw + pad_x
                    shelf_h = max(shelf_h, fh)

            # Re-center overall layout bounding box around (0, 0)
            all_xs = [pt[0] for pt in aligned_pos.values()]
            all_ys = [pt[1] for pt in aligned_pos.values()]
            if all_xs and all_ys:
                mid_x = 0.5 * (min(all_xs) + max(all_xs))
                mid_y = 0.5 * (min(all_ys) + max(all_ys))
                for pt in aligned_pos.values():
                    pt[0] -= mid_x
                    pt[1] -= mid_y

        # 4. Write aligned positions (and viz size/color metadata if missing) onto XML nodes
        for n_el in root.findall(".//g:node", ns):
            nid = str(n_el.attrib["id"])
            if nid not in aligned_pos:
                continue
            sz_meta, rgb_meta = (precomputed_viz.get(nid) if precomputed_viz else None) or ("10.0", ("153", "153", "153"))
            sz_el = n_el.find("viz:size", ns)
            if sz_el is None:
                sz_el = ET.SubElement(n_el, f"{{{viz_ns}}}size")
                sz_el.attrib["value"] = str(sz_meta)
            pos_el = n_el.find("viz:position", ns)
            if pos_el is None:
                pos_el = ET.SubElement(n_el, f"{{{viz_ns}}}position")
            x_val, y_val, z_val = aligned_pos[nid]
            pos_el.attrib["x"] = f"{x_val:.4f}"
            pos_el.attrib["y"] = f"{y_val:.4f}"
            pos_el.attrib["z"] = f"{z_val:.4f}"
            col_el = n_el.find("viz:color", ns)
            if col_el is None:
                col_el = ET.SubElement(n_el, f"{{{viz_ns}}}color")
                col_el.attrib["r"] = str(rgb_meta[0])
                col_el.attrib["g"] = str(rgb_meta[1])
                col_el.attrib["b"] = str(rgb_meta[2])

        # 5. Restore complete original edge set, weights, and attributes from full_graph
        graph_el = root.find("g:graph", ns)
        edge_attrs_el = graph_el.find('g:attributes[@class="edge"]', ns) if graph_el is not None else None
        if graph_el is not None and edge_attrs_el is None:
            edge_attrs_el = ET.Element(f"{{{gexf_ns}}}attributes", {"class": "edge", "mode": "static"})
            graph_el.insert(0, edge_attrs_el)

        edge_attr_id_by_title = {}
        max_attr_id = -1
        for a_el in root.findall(".//g:attributes/g:attribute", ns):
            aid_str = a_el.attrib.get("id", "")
            if aid_str.isdigit():
                max_attr_id = max(max_attr_id, int(aid_str))
        if edge_attrs_el is not None:
            for a_el in edge_attrs_el.findall("g:attribute", ns):
                edge_attr_id_by_title[a_el.attrib["title"]] = a_el.attrib["id"]

        def infer_gexf_type(val):
            if isinstance(val, bool):
                return "boolean"
            if isinstance(val, int):
                return "long"
            if isinstance(val, float):
                return "double"
            return "string"

        edges_el = graph_el.find("g:edges", ns) if graph_el is not None else None
        if graph_el is not None:
            if edges_el is not None:
                edges_el.clear()
            else:
                edges_el = ET.SubElement(graph_el, f"{{{gexf_ns}}}edges")

            for idx_e, (u, v, d) in enumerate(full_graph.edges(data=True)):
                eid_val = str(d.get("id", idx_e))
                w_val = float(d.get("weight", 1.0) or 0.0)
                e_el = ET.SubElement(
                    edges_el,
                    f"{{{gexf_ns}}}edge",
                    {
                        "id": eid_val,
                        "source": str(u),
                        "target": str(v),
                        "weight": f"{w_val:.6f}".rstrip("0").rstrip(".") if w_val != int(w_val) else f"{w_val:.1f}",
                    },
                )
                attvalues_el = None
                for k, val in d.items():
                    if k in ("id", "weight") or val is None:
                        continue
                    if k not in edge_attr_id_by_title and edge_attrs_el is not None:
                        max_attr_id += 1
                        new_aid = str(max_attr_id)
                        ET.SubElement(
                            edge_attrs_el,
                            f"{{{gexf_ns}}}attribute",
                            {"id": new_aid, "title": str(k), "type": infer_gexf_type(val)},
                        )
                        edge_attr_id_by_title[k] = new_aid
                    aid = edge_attr_id_by_title.get(k)
                    if aid is None:
                        continue
                    val_str = ("true" if val else "false") if isinstance(val, bool) else str(val)
                    if attvalues_el is None:
                        attvalues_el = ET.SubElement(e_el, f"{{{gexf_ns}}}attvalues")
                    ET.SubElement(attvalues_el, f"{{{gexf_ns}}}attvalue", {"for": aid, "value": val_str})

        out_buf = io.BytesIO()
        ET.ElementTree(root).write(out_buf, encoding="utf-8", xml_declaration=True)
        return out_buf.getvalue().decode("utf-8")

    def insert_feature(self, cur_pg_id, new_feature):
        #emit_extra=False
        md5=self.feature_index[new_feature].md5
        start=self.feature_index[new_feature].start
        end=self.feature_index[new_feature].end
#         group_id=self.feature_index[new_feature].group_id
        genome_id=self.feature_index[new_feature].genome_id
        sequence_id=self.feature_index[new_feature].contig_id
        if not genome_id in self.pg_graph.nodes[cur_pg_id]['features']:
            self.pg_graph.nodes[cur_pg_id]['features'][genome_id]={sequence_id:[new_feature]}
            if embed_info:
                self.pg_graph.nodes[cur_pg_id]['features']['info'][genome_id]={sequence_id:[{'md5':md5, 'start':start, 'end':end}]}
            insert_level="genome"
        elif not sequence_id in self.pg_graph.nodes[cur_pg_id]['features'][genome_id]:
            self.pg_graph.nodes[cur_pg_id]['features'][genome_id][sequence_id]=[new_feature]
            if embed_info:
                self.pg_graph.nodes[cur_pg_id]['features']['info'][genome_id][sequence_id]=[{'md5':md5, 'start':start, 'end':end}]
            insert_level="contig"
        else:
            #if self.context!="feature":
                #for cf in self.pg_graph.nodes[cur_pg_id]['features'][genome_id][sequence_id]:
                #    #if the distance is < k it is a special case of an 'extra character loop' which requires emitting an extra pg-node
                #    if abs(cf-new_feature)< self.ksize:
                #        emit_extra=True
                #        insert_level=self.context #so there won't be a problem
                #        break
            #if not emit_extra:
                self.pg_graph.nodes[cur_pg_id]['features'][genome_id][sequence_id].append(new_feature)
                if embed_info:
                    self.pg_graph.nodes[cur_pg_id]['features']['info'][genome_id][sequence_id].append({'md5':md5, 'start':start, 'end':end})
                insert_level="feature"
        return (insert_level)

    def detect_conflict(self, new_feature, cur_pg_id):
        genome_id=self.feature_index[new_feature].genome_id
        sequence_id=self.feature_index[new_feature].contig_id
        insert_level=None
        conflict=False
        end_fragments=False
        split=False
        if cur_pg_id == self.feature_index[new_feature].pg_assignment:
            return split, conflict, end_fragments
        if not genome_id in self.pg_graph.nodes[cur_pg_id]['features']:
            insert_level="genome"
        elif not sequence_id in self.pg_graph.nodes[cur_pg_id]['features'][genome_id]:
            insert_level="contig"
        else:
            insert_level="feature"
            split =True
        if self.context_levels[insert_level] > self.context_levels[self.context]:
            conflict=True
            cf = next(iter(self.pg_graph.nodes[cur_pg_id]['features'][genome_id].values()))[0]
            if not split:
                if self.debug:
                    logging.info("conflict between "+str(new_feature)+" and "+str(cf)+" in "+str(cur_pg_id))
                logging.info("conflict between "+self.feature_index[new_feature].feature_ref+" and "+self.feature_index[cf].feature_ref+" in "+str(cur_pg_id))
            #determine if it is conflict class 1
            if self.context == "genome" and insert_level=="contig":
                nf_end=False
                cf_end=False
                i=0
                #check if both conflicting features are within k-distance from the end of a contig
                while i < self.ksize:
                    if self.feature_index[new_feature+i].rf_forward==None or self.feature_index[new_feature+i].rf_reverse==None:
                        nf_end=True
                    elif self.feature_index[new_feature-i].rf_forward==None or self.feature_index[new_feature-i].rf_reverse==None:
                        nf_end=True
                    if self.feature_index[cf+i].rf_forward==None or self.feature_index[cf+i].rf_reverse==None:
                        cf_end=True
                    elif self.feature_index[cf-i].rf_forward==None or self.feature_index[cf-i].rf_reverse==None:
                        cf_end=True
                    if nf_end and cf_end:
                        end_fragments=True
                        break
                    i+=1
            #if self.context!="feature" and \
            #genome_id in self.pg_graph.nodes[cur_pg_id]['features'] and \
            #sequence_id in self.pg_graph.nodes[cur_pg_id]['features'][genome_id]:
            #    for cf in self.pg_graph.nodes[cur_pg_id]['features'][genome_id][sequence_id]:
                    #if the distance is < k it is a special case of an 'extra character loop' which requires emitting an extra pg-node
            #        if abs(cf-new_feature)< self.ksize:
            #            split=True
            
        return split, conflict, end_fragments

    def assign_pg_node(self, prev_feature, new_feature, pg_node, conflicts=None, relative_strand='+'):
        cur_pg_id=None
        #determine if there is a conflict based on mixed bundling
#         group_id=self.feature_index[new_feature].group_id
        genome_id=self.feature_index[new_feature].genome_id
        sequence_id=self.feature_index[new_feature].contig_id
        md5=self.feature_index[new_feature].md5
        start=self.feature_index[new_feature].start
        end=self.feature_index[new_feature].end
        #if there is already a node for this feature

        was_assigned = (self.feature_index[new_feature].pg_assignment != None)
        if was_assigned:
            if (pg_node != None):
                if pg_node != self.feature_index[new_feature].pg_assignment:
                    cur_pg_id = self.feature_index[new_feature].pg_assignment
                    #cur_pg_id, conflict =self.merge_pg_node(self.feature_index[guide].pg_assignment, self.feature_index[new_feature].pg_assignment)
                #else they are EQUAL
                else:
                    cur_pg_id = pg_node
            #else there is no guide but this feature is already assigned
            else:
                cur_pg_id = self.feature_index[new_feature].pg_assignment

        #if this feature has yet to be assigned to a pg-node
        else:
            if self.order_contigs:
                self.contig_order.setdefault(genome_id,OrderedDict()).setdefault(sequence_id, []).append(new_feature)
            if pg_node!=None:
                #REPLACED insert_level=None
                cur_pg_id=pg_node
                insert_level = self.insert_feature(cur_pg_id, new_feature)
                #REPLACED if self.context_levels[insert_level] > self.context_levels[self.context]:
                #REPLACED    conflict=True

            else:
                cur_pg_id=self.num_pg_nodes
                self.num_pg_nodes+=1
#                 self.pg_graph.add_node(cur_pg_id, label=str(self.feature_index[new_feature].group_num), features={genome_id:{sequence_id:[new_feature]}, 'md5':md5, 'start':start, 'end':end})
                if embed_info:
                    self.pg_graph.add_node(cur_pg_id, label=str(self.feature_index[new_feature].group_num), features={genome_id:{sequence_id:[new_feature]}, 'info':{genome_id:{sequence_id:[{'md5':md5, 'start':start, 'end':end}]}}})
                else:
                    self.pg_graph.add_node(cur_pg_id, label=str(self.feature_index[new_feature].group_num), features={genome_id:{sequence_id:[new_feature]}})
            self.feature_index[new_feature].pg_assignment=cur_pg_id
        
        
        if conflicts:
            for c in conflicts:
                self.pg_graph.nodes[cur_pg_id][c] = True
            # else where for more comprehensive marking
            #if conflict == "shift" and not "alternate" in self.pg_graph.nodes[cur_pg_id]:
            #    self.pg_graph.nodes[cur_pg_id]["alternate"]=1

        if not was_assigned or prev_feature != None:
            node_strands = self.pg_graph.nodes[cur_pg_id].setdefault("strands", set())
            node_strands.add(relative_strand)
            if len(node_strands) > 1:
                self.pg_graph.nodes[cur_pg_id]["inverted_block"] = True

        if prev_feature != None :
            prev_pg_id = self.feature_index[prev_feature].pg_assignment
            is_rc = (self.contig_polarity.get((genome_id, sequence_id), 0) == 1)
            if (prev_feature > new_feature) ^ is_rc:
                u_pg, v_pg = cur_pg_id, prev_pg_id
                edge_strand = self.get_relative_strand(prev_feature)
            else:
                u_pg, v_pg = prev_pg_id, cur_pg_id
                edge_strand = relative_strand
            self.construct_pg_edge(u_pg, v_pg, genome_id, sequence_id, strand=edge_strand)
            #if conflict:
            #    tier2=self.conflicts.setdefault(cur_pg_id, {})
            #    conflicted=tier2.setdefault(prev_pg_id, set([]))
            #    conflicted.add(new_feature)
        return cur_pg_id


    def maxInstanceOverlap(self, instance_key, comparison_list):
        instance_parts=set(instance_key.split('.'))
        max_intersect = 0
        max_key = []
        for c in comparison_list:
            cur_parts=set(c.split('.'))
            cur_intersect = len(instance_parts.intersection(cur_parts))
            if cur_intersect > max_intersect:
                max_intersect = cur_intersect
                max_key = [c]
            elif cur_intersect > 0 and cur_intersect == max_intersect:
                max_key.append(c)
        if len(max_key) == 0:
            return [None]
        else:
            return max_key



    class featureContext():
        def __init__(self, kmer_side, direction, rhs_feature, prev_feature, new_feature, leaving_feature, conflict, split):
            self.kmer_side=kmer_side
            self.direction=direction
            self.rhs_feature=rhs_feature
            self.prev_feature=prev_feature
            self.new_feature=new_feature
            self.leaving_feature=leaving_feature
            self.conflict=conflict
            self.split=split


    def findKConflicts(self, pre_assignments, conflict_assignments):
        i=self.ksize-1
        while i >= 0:
            #conflicts can only happen for pre-existing nodes.
            for pg in pre_assignments[i]["assignments"]:
                num_regular =0
                num_c1 =0
                for ik, features in pre_assignments[i]["assignments"][pg]["features"].items():
                    for f in features:
                        #think about how the conflict should be represented overall
                        #look at the data structure required for determineAssignments
                        #start with that.
                        shift, conflict, end_fragments = self.detect_conflict(f.new_feature, pg)
                        if shift:
                            conflict_assignments[i]["shift"].setdefault(pg, {'features':{}})
                            conflict_assignments[i]["shift"][pg]["features"].setdefault(ik,set([])).update(features)
                            #self.no_edge.add(pg)
                        elif end_fragments:
                            conflict_assignments[i]["c2_conflict"].setdefault(pg, {'features':{}})
                            conflict_assignments[i]["c2_conflict"][pg]["features"].setdefault(ik,set([])).update(features)
                            #self.no_edge.add(pg)
                        elif conflict:
                            conflict_assignments[i]["c1_conflict"].setdefault(pg, {'features':{}})
                            conflict_assignments[i]["c1_conflict"][pg]["features"].setdefault(ik,set([])).update(features)
                            num_c1+=1
                            #self.no_edge.add(pg)
                        else:
                            num_regular +=1

            i-=1            


    #considering available guides/pg-nodes and conflicts to determine round of assignments
    #put new node assignments under None
    def determineAssignments(self, feature_pile, pre_assignments, cur_node, conflicts=None):
        if conflicts == None:
            i=self.ksize-1
            while i >= 0:
                for ik, features in feature_pile[i]["by_instance"].items():
                    # 1. Separate guided features from unguided features
                    guided_assignments = collections.defaultdict(set)
                    unguided_features = set()
                    
                    max_keys = self.maxInstanceOverlap(ik, pre_assignments[i]["inst_key_map"].keys())
                    valid_pgs = set()
                    if max_keys[0] is not None:
                        for k in max_keys:
                            mapped_pgs = pre_assignments[i]["inst_key_map"][k]
                            if isinstance(mapped_pgs, set):
                                valid_pgs.update(mapped_pgs)
                            else:
                                valid_pgs.add(mapped_pgs)
                            
                    for f in features:
                        f_signed = self.sign_feature(f.new_feature, f.direction)
                        assigned_to_guide = False
                        
                        # Check if this specific feature is a known guide for any valid_pg
                        for pg in valid_pgs:
                            if pg in pre_assignments[i]["assignments"] and ik in pre_assignments[i]["assignments"][pg]["guides"]:
                                if f_signed in pre_assignments[i]["assignments"][pg]["guides"][ik]:
                                    guided_assignments[pg].add(f)
                                    assigned_to_guide = True
                                    break
                            if pg in pre_assignments[i]["new_nodes"] and ik in pre_assignments[i]["new_nodes"][pg]["guides"]:
                                if f_signed in pre_assignments[i]["new_nodes"][pg]["guides"][ik]:
                                    guided_assignments[pg].add(f)
                                    assigned_to_guide = True
                                    break
                        
                        if not assigned_to_guide:
                            unguided_features.add(f)
                            
                    # 2. Process guided features (they go exactly to their guided PGs)
                    for pg, sub_features in guided_assignments.items():
                        block = "assignments" if pg in pre_assignments[i]["assignments"] else "new_nodes"
                        cur_assignments = pre_assignments[i][block][pg]["features"].setdefault(ik, set())
                        cur_assignments.update(sub_features)
                        
                    # 3. Process unguided features (close SNP bubbles or emit new node)
                    if unguided_features:
                        if valid_pgs:
                            max_f = -1
                            best_pg = None
                            for pg in valid_pgs:
                                n_f = self.num_features_pg_node(pg) if type(pg) != str else 0
                                if n_f > max_f:
                                    max_f = n_f
                                    best_pg = pg
                            block = "assignments" if best_pg in pre_assignments[i]["assignments"] else "new_nodes"
                            if ik not in pre_assignments[i]["inst_key_map"]:
                                guide_feature = next(iter(unguided_features))
                                self.track_guide(pre_assignments, guide_feature.new_feature, i, negative=guide_feature.direction, target_pg=best_pg, new_node=(block == "new_nodes"))
                            cur_assignments = pre_assignments[i][block][best_pg]["features"].setdefault(ik, set())
                            cur_assignments.update(unguided_features)
                        else:
                            # No guides exist at all! Create a new node for them.
                            tmp_id = "nn"+str(len(pre_assignments[i]["new_nodes"].keys()))
                            guide_feature = next(iter(unguided_features))
                            self.track_guide(pre_assignments, guide_feature.new_feature, i, negative=guide_feature.direction, target_pg=tmp_id, new_node=True)
                            
                            cur_assignments = pre_assignments[i]["new_nodes"][tmp_id]["features"].setdefault(ik, set())
                            cur_assignments.update(unguided_features)
                i-=1
        else:
            i=self.ksize-1
            while i >= 0:
                #if there is a shift conflict create a new node. only need the pg_node and the offending pre_assignment instance key
                if "shift" in conflicts[i] and len(conflicts[i]["shift"]) > 0:
                    for pg in conflicts[i]["shift"]:
                        for ik in conflicts[i]["shift"][pg]["features"]:
                            self.alt_counter+=1
                            tmp_id = "nn"+str(len(pre_assignments[i]["new_nodes"].keys()))
                            pre_assignments[i]["new_nodes"].setdefault(tmp_id, {'guides':{},'features':{}})
                            pre_assignments[i]["new_nodes"][tmp_id]["features"][ik]=conflicts[i]["shift"][pg]["features"][ik]
                            #take out features of pre_assignments
                            pre_assignments[i]["assignments"][pg]["features"].pop(ik)
                i-=1

    
    #store alternate pg-nodes at a given k-position
    def storeAlternates(self, pg_ids):
        assert type(pg_ids == set)
        combined = set(pg_ids)
        for i in pg_ids:
            if i in self.pg_node_alt:
                combined.update(self.pg_node_alt[i])
        for i in combined:
            self.pg_node_alt[i] = combined

    #make assignments that are in pre_assignments
    def makeAssignments(self, pre_assignments, conflicts):
        i=self.ksize-1
        while i >= 0:
            alt_nodes = set([])
            alt_nodes.update(pre_assignments[i]["assignments"].keys())
            has_shift = ("shift" in conflicts[i] and len(conflicts[i]["shift"]) > 0)
            for pg in pre_assignments[i]["assignments"]:
                conflict_status = []
                if ("shift" in conflicts[i] and pg in conflicts[i]["shift"]):
                    conflict_status.append("repeat_ambiguity")
                if ("c2_conflict" in conflicts[i] and pg in conflicts[i]["c2_conflict"]):
                    conflict_status.append("assembly_repeat_break")
                if ("c1_conflict" in conflicts[i] and pg in conflicts[i]["c1_conflict"]):
                    conflict_status.append("synteny_breakpoint")

                if conflict_status and pg in self.pg_graph.nodes:
                    for c in conflict_status:
                        self.pg_graph.nodes[pg][c] = True

                for ik, features in pre_assignments[i]["assignments"][pg]["features"].items():
                    for f in features:
                        rel_strand = self.get_relative_strand(f.new_feature)
                        self.assign_pg_node(prev_feature=f.prev_feature, new_feature=f.new_feature, pg_node=pg, conflicts=conflict_status, relative_strand=rel_strand)
            new_node_conflicts = ["repeat_ambiguity"] if has_shift else []
            for pg in pre_assignments[i]["new_nodes"]:
                new_pg = None
                for ik, features in pre_assignments[i]["new_nodes"][pg]["features"].items():
                    for f in features:
                        rel_strand = self.get_relative_strand(f.new_feature)
                        new_pg=self.assign_pg_node(prev_feature=f.prev_feature, new_feature=f.new_feature, pg_node=new_pg, conflicts=new_node_conflicts, relative_strand=rel_strand)
                        alt_nodes.add(new_pg)
            if len(alt_nodes) > 1: self.storeAlternates(alt_nodes)
            i-=1

    #walk down the kmer and fill out to_assign
    #process features remaining in cur_node.features
    #targets organized as targets["left" & "right" == 0 & 1][ "increasing" & "decreasing" == 0 & 1 ]
    #targets are all RHS representative
    def kfill_feature_pile(self, feature_pile, pre_assignments, cur_node, prev_node, temp_self_queue, temp_reg_queue, node_bundles, targets):
            i=0
            while i < self.ksize: #because any features remaining represent "new" threads need to assign the entire k-mer
                for direction in self.target_cat:
                    if targets != None:
                        feature_sets = [("old", self.ksize-1 ,targets[0][direction]), ("old", 0,targets[1][direction]), ("new",None,cur_node.features[direction])]
                    else: feature_sets = [("new",None,cur_node.features[direction])]
                    for status, skip_count, to_fill in feature_sets:
                        for rhs_feature in to_fill:
                            new_feature_adj= i
                            prev_feature_adj=i-1
                            #TODO Consider adjusting this based on signed features.
                            #TODO Consider what would be necessary to adapt this to consistency use for palindrome
                            if not direction:
                                new_feature_adj=new_feature_adj*-1
                                prev_feature_adj=prev_feature_adj*-1
                            new_feature=rhs_feature+new_feature_adj
                            instance_key = self.feature_index[new_feature].instance_key
                            prev_feature= rhs_feature+prev_feature_adj if i > 0 else None 
                            if status == "new":
                                #cur_node.features[direction].remove(rhs_feature)
                                cur_node.assigned_features[direction].add(rhs_feature) #only track rhs.
                                #there are two cases where the feature could be about to leave the kmer-frame. If they are on the left or right of the kmeri
                                if i == 0:
                                    #this feature is on the rhs of kmer
                                    self.queueFeature(cur_node, 1, direction, new_feature, temp_self_queue, temp_reg_queue, node_bundles, up_node=prev_node)
                                if i == self.ksize-1:
                                    #this feature is on the lhs of kmer
                                    self.queueFeature(cur_node, 0, direction, new_feature, temp_self_queue, temp_reg_queue, node_bundles, up_node=prev_node)
                            #only want to fill features/track guides that are from new (non-targets) and from the parts 
                            if status == "new" or i != skip_count:
                                if self.feature_index[new_feature].pg_assignment != None:
                                    self.track_guide(pre_assignments, new_feature, self.ksize-(i+1), negative=direction)
                                if status != "old":
                                    #track feature to "add" in case of anchor instance key expansion AND/OR pg-edge addition
                                    feature_info=self.featureContext(self.ksize-(i+1), direction, rhs_feature, prev_feature, new_feature, leaving_feature=None, conflict=False, split=False)
                                    self.track_feature(self.ksize-(i+1), feature_pile, new_feature, feature_info, instance_key)
                i+=1

    def getFeatureRecord(self, feature):
        return self.feature_index[abs(feature)]

    def getColumnGuides(self, pre_assignments, col):
        result_guides =set([])
        for pg_node in pre_assignments[col]["assignments"]:
            for instance_key in pre_assignments[col]["assignments"][pg_node]:
                for instance_key in pre_assignments[col]["assignments"][pg_node]["guides"]:
                    result_guides.update(pre_assignments[col]["assignments"][pg_node]["guides"][instance_key])
        return result_guides


    #walk down the kmer and fill out guides based on those present on LHS or RHS
    #features are signed in pre_assignments
    def fill_guides(self, pre_assignments):
        lhs =self.getColumnGuides(pre_assignments, 0)
        rhs =self.getColumnGuides(pre_assignments, self.ksize-1)
        count = 1
        while count < self.ksize:
            for sf in lhs:
                cur_sf = sf + count
                if self.getFeatureRecord(cur_sf).pg_assignment != None:
                    self.track_guide(pre_assignments, abs(cur_sf), count, negative=(cur_sf < 0)) 
            for sf in rhs:
                cur_sf = sf - count
                if self.getFeatureRecord(cur_sf).pg_assignment != None:
                    self.track_guide(pre_assignments, abs(cur_sf), (self.ksize-1)-count, negative=(cur_sf < 0))
            count+=1


    #keep track of which nodes are available for assignment in this 'column' of the kmer
    def track_guide(self, pre_assignments, unsigned_guide, col, negative, target_pg=None, new_node=False):
        new_guide = self.sign_feature(unsigned_guide, negative)
        guide_ikey=self.getFeatureRecord(new_guide).instance_key
        if target_pg == None:
            target_pg =self.getFeatureRecord(new_guide).pg_assignment
            if target_pg == None:
                raise Exception("LogicError")
        if not new_node:
            pre_assignments[col]["assignments"].setdefault(target_pg, {'guides':{},'features':{}})
            pre_assignments[col]["assignments"][target_pg]['guides'].setdefault(guide_ikey, set([])).add(new_guide)
            pre_assignments[col]["inst_key_map"].setdefault(guide_ikey, set()).add(target_pg)
        else:
            pre_assignments[col]["new_nodes"].setdefault(target_pg, {'guides':{},'features':{}})
            pre_assignments[col]["new_nodes"][target_pg]['guides'].setdefault(guide_ikey, set([])).add(new_guide)
            pre_assignments[col]["inst_key_map"].setdefault(guide_ikey, set()).add(target_pg)
            

    def track_feature(self, col, feature_pile, new_feature, feature_info, instance_key):
        if not new_feature in feature_pile[col]['all_features']:
            feature_pile[col]['by_instance'].setdefault(instance_key, set([])).add(feature_info)
            feature_pile[col]['all_features'].add(new_feature)

    #right now kmer_side is 0 to indicate left and 1 to indicate right
    def side_to_kcoord(self, kmer_side):
        answer = kmer_side*self.ksize
        if answer > 0:
            answer-=1
        return answer

    #make a feature negative if it is present in a decreasing L to R series in this kmer
    def sign_feature(self, feature, negative):
        if negative:
            return feature * -1
        else:
            return feature


    def expand_features(self, prev_node, cur_node, targets, guide_array, node_queue, node_bundles,up_targets=False):
        pre_assignments = [dict(new_nodes=dict(), inst_key_map=dict(), assignments=dict()) for x in range(self.ksize)] # used to track which features are to be assigned to which pg-nodes. k dictionaries {pg_node_id: {"guides":{instance_key:set([feature_id])}, "features":{instance_key:set([feature_id])}}}
        conflict_assignments = [dict(shift=dict(), c1_conflict=dict(), c2_conflict=dict()) for x in range(self.ksize)] # used to track which features being assigned have conflicts
        feature_pile = [dict(by_instance=dict(), all_features=set([])) for x in range(self.ksize)] # which features to assign, organized by instance_key. k dictionaries {"by_instance": {instance_key:set([feature_id])}, "all_features":set([feature_id])}

        if self.debug:
            self.visit_number+=1
            existing_label = self.rf_graph.nodes[cur_node.nodeID]["visit"]
            self.rf_graph.nodes[cur_node.nodeID]["visit"] =  ",".join([str(self.visit_number),existing_label]) if len(existing_label) else str(self.visit_number)
            logging.debug("visiting rf-"+str(cur_node.nodeID)+" number of pg-nodes is "+str(self.pg_graph.number_of_nodes()))
        #sys.stderr.write("number of pg-nodes is "+str(self.pg_graph.number_of_nodes())+"\n")
        num_targets=0
        if (targets!=None):
            num_targets=len(targets[0][0])+len(targets[0][1])+len(targets[1][0])+len(targets[1][1])
        rhs_guide=rhs_guide_cat=None
        self.target_cat=[0,1]
        target_guides={} #store available guides under their instance_key
        pg_set=set([]) # all the different pg_nodes these features could be assigned to
        
        
        #PHASE 1: Establish if any features have already been assigned, so that they can be used as guides for pg-assignment
        #TODO from the revist guide populate the to_assign structure
        #NOTE that the revist guide itself needs to be restructured to include the multiple choices that may have been present or created on the last visit
        #Assuming its possible for that to happen in a palindrome or duplicate node 
        #for guide_array in revisit_guides: #a guide is incoming when pass up new info to a non-anchor nonde via DFS ascending. and need to pass the information DOWN to a node that has already been visited
        if guide_array != None:
            rhs_guide=guide_array[0] #NOTE this could be combined with incoming guide parameter (maybe) since it will need a similar structure
            new_guide_cat=guide_array[1] #used if there are new things in this anchor node
            new_guide_side=guide_array[2]#only really needed if this is a palindrome THIS NEEDS TO BE RENAMED. Its actually the side of the kmer that the guide is good for.
            #this is a bit complicated. if the kmer is a palindrome you can't be sure what side of the kmer the feature will be on except from the previous kmer(s) and the features passed in 
            #from it (which is why a palindrome isn't an anchor node). In each kmer's data structure only the RHS feature is recorded. A revist guide is only used when this node has 
            #already been visited.
            #What happens next is the incoming guide is converted to the RHS of this kmer based on the information about what the edge type implies about the direction/side
            if rhs_guide != None:
                #TODO find the correct location to flag if there are multiple guides necessary in a duplicate or palindrome node
                #TODO bring the storage of guides in here from the parent function since need to have multiple
                #TODO NOTE can use the visit numbers as references to array of guides. though that supposes the current system isn't good enough
                rhs_adj_info=self.rhs_adj_table[new_guide_cat][new_guide_side]
                #the new guide is signed so can do simple increment/decrement depending on LHS or RHS. always take abs() to get actual ID
                new_guide= rhs_guide + rhs_adj_info['new_feature_adj'] #guides are aligned to the right side and walked left from there
                #REPLACED instance_key = self.feature_index[new_guide].instance_key
                self.track_guide(pre_assignments, new_guide, self.side_to_kcoord(new_guide_side), negative=new_guide_cat)
                # SEE IF YOU CAN GET AWAY WITHOUT DOING THIS TILL YOU NEED IT self.fill_guides(pre_assignments, rhs_guide, rhs_adj_info['new_feature_adj'])
                #REPLACED pg_set.add(self.feature_index[new_guide].pg_assignment)
                #REPLACED target_guides[instance_key]=[new_guide]

                        
        #whether this is an anchor or not there will be targets passed down if it is not the start of a traversal.
        temp_self_queue=[]
        temp_reg_queue=[]
        if (num_targets>0):
            # if there are targets then this isn't the first node visited
            # this means only one new column aka 'character' in the kmer needs to be expanded 
            # no matter which feature is being 'targeted' only the RHS of this kmer exists in the features structure.
            #targets organized as targets["left" & "right" == 0 & 1][ "increasing" & "decreasing" == 0 & 1 ]
            #REPLACED currently_seen=set([])

            #REPLACED available_nodes=set([])
            #PROCESS TARGETS
            for kmer_side in self.target_cat:
                for direction in self.target_cat:
                    rhs_adj_info=self.rhs_adj_table[direction][kmer_side]
                    #get the targets that have been assigned
                    for rhs_feature in targets[kmer_side][direction]:
                        new_feature=rhs_feature + rhs_adj_info['new_feature_adj']
                        prev_feature= rhs_feature + rhs_adj_info['prev_feature_adj']
                        leaving_feature=rhs_feature + rhs_adj_info['leaving_feature_adj']
                        cur_instance_key = self.feature_index[new_feature].instance_key
                        edge_only=False
                        if not rhs_feature in cur_node.features[direction]:
                            if not rhs_feature in cur_node.assigned_features[direction]:
                                logging.warning("missing projected "+str(rhs_feature)+" in "+str(cur_node.nodeID)+" from "+str(prev_node.nodeID))
                                raise Exception("LogicError")
                            elif self.feature_index[new_feature].pg_assignment != None:
                                #construct pg-edge to previously created node
                                edge_only=True
                                gen_id = self.feature_index[new_feature].genome_id
                                seq_id = self.feature_index[new_feature].contig_id
                                is_rc = (self.contig_polarity.get((gen_id, seq_id), 0) == 1)
                                prev_pg_id = self.feature_index[prev_feature].pg_assignment
                                cur_pg_id = self.feature_index[new_feature].pg_assignment
                                if (prev_feature > new_feature) ^ is_rc:
                                    u_pg, v_pg = cur_pg_id, prev_pg_id
                                    edge_strand = self.get_relative_strand(prev_feature)
                                else:
                                    u_pg, v_pg = prev_pg_id, cur_pg_id
                                    edge_strand = self.get_relative_strand(new_feature)
                                self.construct_pg_edge(u_pg, v_pg, gen_id, seq_id, strand=edge_strand)
                            else:
                                logging.warning("pre-processed, unassigned target "+str(new_feature)+" in "+str(cur_node.nodeID)+" from "+str(prev_node.nodeID))
                                raise Exception("LogicError")
                        else:
                            #this initial loop through the targets is really just to see if any have been assigned
                            if self.feature_index[new_feature].pg_assignment != None:
                                #REPLACED rhs_guide = rhs_feature
                                #REPLACED rhs_guide_cat=direction
                                #REPLACED rhs_guide_side=kmer_side #need this for palindromes
                                #REPLACED pg_set.add(self.feature_index[new_feature].pg_assignment)
                                #REPLACED target_guides.setdefault(instance_key,[]).append(new_feature)
                                self.track_guide(pre_assignments, new_feature, self.side_to_kcoord(kmer_side), negative=direction)
                            #else:
                            cur_node.features[direction].remove(rhs_feature)
                            cur_node.assigned_features[direction].add(rhs_feature) #only track rhs.
                            cur_info=self.featureContext(kmer_side, direction, rhs_feature, prev_feature, new_feature, leaving_feature, False, False)
                            self.track_feature(self.side_to_kcoord(kmer_side), feature_pile, new_feature, cur_info, cur_instance_key)
                        if up_targets:#if up_targets is true then these features were returned from a DFS exploration of an anchor node and passed here as target.
                            #when queueing based on return 'new' features make sure don't do a DFS "up"
                            q_rfid = self.queueFeature(cur_node, (not kmer_side), direction, leaving_feature, temp_self_queue, temp_reg_queue, node_bundles, up_node=prev_node) #no prevent_node
                        elif not edge_only:
                            q_rfid = self.queueFeature(cur_node, (not kmer_side), direction, leaving_feature, temp_self_queue, temp_reg_queue, node_bundles) #no prevent_node

                    #in the case of an anchor node also add non-target features as potential guides
                    #but to be used here they must be on the same side/direction as incoming targets
                    #REPLACED if cur_node.anchorNode() and len(targets[kmer_side][direction]):
                    #REPLACED    for rhs_feature in cur_node.features[direction]:
                    #REPLACED        potential_guide = rhs_feature + rhs_adj_info['new_feature_adj']
                    #REPLACED        if self.feature_index[potential_guide].pg_assignment != None:
                                #REPLACED pg_set.add(self.feature_index[potential_guide].pg_assignment)
                                #REPLACED instance_key= self.feature_index[potential_guide].instance_key
                                #REPLACED target_guides.setdefault(instance_key,[]).append(potential_guide)
                    #REPLACED            self.track_guide(pre_assignments, potential_guide, self.side_to_kcord(kmer_side))
                                
            #if there is nothing to assign leave
            #REPLACED num_features= sum(len(i["all_features"]) for i in to_assign)
            #REPLACED if num_features == 0:
            #REPLACED    return

            #PHASE 2:
            #Determine the best guide to use



        #the only place where all k-features are added is at an anchor node if there are features that are not currently part of a bundle
        #if a "feature thread" is already in the bundle then the previous k-1 features have been processed
        #in that case the previous k-1 features should have already been checked for anchor instance expansion
        if cur_node.anchorNode():
            #if this is an anchor node and a starting node then everything needs to expanded/assigned to a pg-node
            #if this is an anchor node and had targets incoming then everything remaining is new and needs to be fully expanded
            #at this point anything remaining is regarded as 'new' and can be passed as targets up or down !!!!!
            #rhs_guide is used to track a feature "thread" that has already been assigned so that current features can be assigned to the correct pg_node
            self.kfill_feature_pile(feature_pile, pre_assignments, cur_node, prev_node, temp_self_queue, temp_reg_queue, node_bundles, targets)
            self.fill_guides(pre_assignments)
            cur_node.features[0]=set([])#after assigning all features clear it out.
            cur_node.features[1]=set([])#after assigning all features clear it out.
	
        if self.traverse_priority == "area":
            #mod these to sort based on maximum area next
            temp_self_queue.sort(key=lambda x: self.rfNodeToMaxAlignArea(x[0],node_bundles), reverse=True)
            temp_reg_queue.sort(key=lambda x: self.rfNodeToMaxAlignArea(x[0],node_bundles), reverse=True)

        node_queue.extendleft(temp_self_queue)
        node_queue.extend(temp_reg_queue)


        #anchor_expanded=False
        #anchor_expanded = self.anchorInstanceExpansion(feature_pile)

        self.determineAssignments(feature_pile, pre_assignments, cur_node, conflicts=None)
        self.findKConflicts(pre_assignments, conflict_assignments)
        self.determineAssignments(feature_pile, pre_assignments, cur_node, conflict_assignments)
        self.makeAssignments(pre_assignments, conflict_assignments)
        #self.storeGuides(pre_assignments)
        #end expand_features






    class VisitPack():
        def __init__(self, prev_node, cur_node, targets, guide):
            self.prev_node=prev_node
            self.cur_node=cur_node
            self.targets=targets
            self.guide=guide
            self.node_bundles={}#organized by rf-node id, values are next features "bundle" to look for (in case of palindrome or duplicate)
            self.node_queue=deque()#tuples of (next rf-node id to visit, the guide to send to it, and the next features to look for)
            self.new_targets=deque()
            self.visited=False
    
    #get a guide from a target bundle
    #this is used when new targets are returned from DFS/TFS.
    #Because of this the new target will be on the opposte side than the previous targets
    def getTargetGuide(self,targets):
        kmer_side=0
        guide=None
        while kmer_side < len(targets):
            if guide != None:
                break
            direction=0
            while direction < len(targets[kmer_side]):
                if len(targets[kmer_side][direction]) > 0:
                    guide = (next(iter(targets[kmer_side][direction])), direction, not kmer_side)
                    break
                direction+=1
            kmer_side+=1
        if guide == None:
            raise Exception("LogicError")
        return guide



    #non-recursive version of tfs_expand
    def tfs_expand_nr(self, prev_node, cur_node,targets, guide):
        tfs_stack=[]
        tfs_stack.append(self.VisitPack(prev_node,cur_node,targets,guide))
        pv=None #pv previous visit
        while len(tfs_stack):
            cv=tfs_stack.pop() #cv current visit
            if not cv.visited:
                self.expand_features(cv.prev_node, cv.cur_node, cv.targets, cv.guide, cv.node_queue, cv.node_bundles)
                cv.visited=True
            next_visit=None # this is temp
            if len(cv.node_queue):
                next_node_id, next_guide= cv.node_queue.popleft()
                next_node=self.rf_node_index[next_node_id]
                next_targets=cv.node_bundles[next_node_id]
                cv.node_bundles[next_node_id]=[[set([]),set([])],[set([]),set([])]]
                next_visit=self.VisitPack(prev_node=cv.cur_node, cur_node=next_node, targets=next_targets, guide=next_guide)
                if next_node == cur_node.nodeID: #self loop special case. use same bundles
                    next_visit.node_bundles=cv.node_bundles
            if len(cv.node_queue) == 0 and next_visit==None:
                if pv!= None and -1 in cv.node_bundles: # -1 is used to track 'new' threads exposed by anchor node that are to be passed 'up'
                    pv.new_targets.append(cv.node_bundles[-1])
            else:
                tfs_stack.append(cv)
            if next_visit != None:
                tfs_stack.append(next_visit)
            if not cv.cur_node.anchorNode():
                while len(cv.new_targets):
                    cntargets=cv.new_targets.popleft()
                    new_guide= self.getTargetGuide(cv.targets)#can be any feature just assigned.
                    #after this or during this...need to think about the forking guide problem wrt restoring things into the queue
                    #if there are return targets and a guide for this node...it means a guide needs to be projected to go with all those nodes that have already been visited by TFS
                    #so if there is a guide: 
                    self.expand_features(cv.prev_node, cv.cur_node, targets=cntargets, guide_array=new_guide, node_queue=cv.node_queue, node_bundles=cv.node_bundles, up_targets=True)
            pv=cv

class pFamGraph(nx.DiGraph):
    def __init__(self):
        nx.DiGraph.__init__(self)


def main():
    panaconda_version = get_panaconda_version()
    parser = argparse.ArgumentParser()

    parser.set_defaults(file_type="patric_tab")
    parser.add_argument(
        "--version",
        "-V",
        action="version",
        version=f"panaconda {panaconda_version}",
        help="show program's version number and exit",
    )
    #parser.add_argument('--break_conflict', help='Uses methods for dealing with latent updating to APIs', required=False, default=False, action='store_true')
    parser.add_argument('--no_function', help='no functions as labels. keep file size smaller.', required=False, default=False, action='store_true')
    parser.add_argument('--order_contigs', choices=["none","area","tfs"], help='produce output that orders contigs for rectilinear layout', required=False, default="none")
    parser.add_argument('--contig_output', help='output file that orders contigs for rectilinear layout', required=False, default=None)
    parser.add_argument('--layout', help='run gephi layout code for gexf', required=False, default=False, action='store_true')
    parser.add_argument('--layout_mode', choices=['decoupled', 'classic'], default='classic', required=False, help="Layout spring mode when --layout is active: 'classic' (default) lays out the raw coupled graph; 'decoupled' decouples cross-replicon bridges and long-range jump chords during Yifan Hu Multilevel + Procrustes alignment.")
    parser.add_argument("--output", type=str, help="the path and base name give to the output files. if not given goes to stdout", required=False, default=sys.stdout)
    parser.add_argument("--rfgraph", type=str, help="create rf-graph gexf file at the following location", required=False, default=None)
    parser.add_argument("--diversity", type=str, help="calculate diversity quotient according to given taxa level", required=False, default="genus", choices=["genus","species"])
    parser.add_argument("--alpha", type=str, help="alphabet i.e. 'family type' to use", required=False, default="pgfam_id", choices=["figfam_id","plfam_id","pgfam_id"])
    input_type = parser.add_mutually_exclusive_group()
    input_type.add_argument("--patric", dest="file_type", help="table specifying the group, genome, contig, feature, and start in sorted order", action='store_const', const="patric_tab")
    input_type.add_argument("--patric_genomes", dest="file_type", action='store_const', const="patric_genomes", help="use the files listed in --feature_files as a comma or tab separated file specifying genome ids to pull from patric. automatically downloads and uses the data stream for those genome ids.")
    
    parser.add_argument("--feature_selector", type=str, required=False, default="genome_id", choices=["genome_id", "accession"], help="What key to use to filter the results from a patric stream. Only has an effect if the --patric_genomes flag is also used.")
    parser.add_argument("--context", type=str, required=False, default="genome", choices=["genome","contig","feature"], help="the synteny context")
    parser.add_argument("--ksize", type=int, default=3, required=False, choices=range(3,10), help="the size of the kmer to use in constructing synteny")
    parser.add_argument("--min", type=int, default=1, required=False, help="minimum required sequences aligned to be in the resulting graph")
    parser.add_argument("--gfa", type=str, help="Output the Pan-Synteny graph in GFA v1.1 format", required=False, default=None)
    parser.add_argument("--embed_info", help="MD5 and coordinates will be embedded at each node", required=False, default=False , action='store_true')
    parser.add_argument("--gexf_directed", action='store_true', help="Keep the GEXF graph directed (by default it is converted to an undirected graph for UI/Layout compatibility)")
    parser.add_argument("feature_files", type=str, nargs="*", default=["-"], help="Files of varying format specifing group, genome, contig, feature, and start in sorted order. stdin also accepted")


    if len(sys.argv) < 2:
        parser.print_help()
        sys.exit()
    pargs = parser.parse_args()
    if type(pargs.output) == str:
        logging.basicConfig(filename=pargs.output+'.log.txt',level=logging.INFO, filemode='w', format='%(message)s')
    root = logging.getLogger()
    handler = logging.StreamHandler(sys.stderr)
    handler.setLevel(logging.WARNING)
    formatter = logging.Formatter('%(asctime)s - %(message)s')
    handler.setFormatter(formatter)
    root.addHandler(handler)
    logging.warning(f"Panaconda v{panaconda_version}")
    global embed_info
    embed_info=pargs.embed_info

    gmaker=GraphMaker(feature_files=pargs.feature_files, feature_selector=pargs.feature_selector, file_type=pargs.file_type, context=pargs.context, ksize=pargs.ksize, break_conflict=False, label_function= (not pargs.no_function),diversity=pargs.diversity, minSeq=pargs.min, alpha=pargs.alpha)
    if pargs.order_contigs !="none":
        if pargs.contig_output == None:
            sys.stderr.write("Need contig_ouptut parameter specified to output contig ordering\n")
            sys.exit()
        gmaker.order_contigs=True
        if pargs.order_contigs == "area":
            gmaker.traverse_priority = pargs.order_contigs
    gmaker.processFeatures()
    gmaker.RF_to_PG()
    if pargs.rfgraph != None:
        nx.readwrite.write_gexf(gmaker.rf_graph, pargs.rfgraph)
    gmaker.checkPGGraph()
    gmaker.checkRFGraph()
    gmaker.calcStatistics()
    gmaker.compute_graph_metrics()
    gmaker.detect_and_annotate_superbubbles()

    alt_paths_count, scaffolds_count = gmaker.flag_bridges()
    inversions_count, sv_edges_count = gmaker.tag_structural_variants()

    block_ids = gmaker.annotate_major_blocks_tfs(min_node_fraction=0.05) # Any component < 5% of nodes is a "Fragment"

    if pargs.gfa:
        gmaker.export_gfa(pargs.gfa)

    # Create the summary JSON blob and write TSV reports BEFORE serialize_graph_for_gexf mutates sets/dicts
    contig_map = {gen_id: list(contigs.keys()) for gen_id, contigs in gmaker.replicon_map.items()}
    total_contigs = sum(len(contigs) for contigs in contig_map.values())

    # Dynamically tally the biological ontology tags
    cnv_clusters = set()
    local_cnv_clusters = set()
    fragmented_cnv_clusters = set()
    remote_cnv_clusters = set()
    superbubbles = set()
    synteny_breakpoints_count = 0
    assembly_repeat_breaks_count = 0
    
    for n, d in gmaker.pg_graph.nodes(data=True):
        # Unique Paralogs
        if d.get("cnv_cluster_id", 0) > 0:
            cnv_clusters.add(d["cnv_cluster_id"])
            if d.get("repeat_ambiguity"):
                local_cnv_clusters.add(d["cnv_cluster_id"])
            if d.get("repeat_ambiguity_fragmentation"):
                fragmented_cnv_clusters.add(d["cnv_cluster_id"])
            if d.get("remote_cnv"):
                remote_cnv_clusters.add(d["cnv_cluster_id"])
        
        # Unique Superbubbles
        sb_val = d.get("superbubble_id", set())
        if isinstance(sb_val, set):
            superbubbles.update(sb_val)
        elif sb_val:
            superbubbles.update(str(sb_val).split(","))
        
        # Unique Breakpoint Nodes
        if d.get("synteny_breakpoint"):
            synteny_breakpoints_count += 1
        if d.get("assembly_repeat_break"):
            assembly_repeat_breaks_count += 1

    rearr_jct_count = getattr(gmaker, "rearrangement_junctions_count", sv_edges_count)
    trans_bridge_count = getattr(gmaker, "translocation_bridges_count", 0)

    # Compile the strict event counts
    summary_dict = {
        "total_genomes": len(gmaker.replicon_map),
        "total_contigs": total_contigs,
        "total_features": len(gmaker.feature_index),
        "total_nodes": gmaker.pg_graph.number_of_nodes(),
        "superbubbles": len(superbubbles),
        "copy_number_variants": len(cnv_clusters),
        "local_cnv": len(local_cnv_clusters),                                    # Localized / tandem CNV clusters
        "remote_cnv": len(remote_cnv_clusters),                                  # Remote / multi-locus CNV clusters (segmental duplications)
        "alternative_paths": alt_paths_count,                                    # Local collinear accessory islands & indels
        "translocation_bridges": trans_bridge_count,                             # Cross-locus & replicon bridges
        "structural_rearrangements": synteny_breakpoints_count,                  # TFS anchor-collision synteny breakpoints
        "rearrangement_junctions": rearr_jct_count,                              # Non-bubble rearrangement boundary edges
        "inverted_blocks": inversions_count,                                     # 1 block = 1 event
        "assembly_breaks": assembly_repeat_breaks_count + scaffolds_count,       # Shattered repeat nodes + Scaffold bridges
        "fragmented_cnv": len(fragmented_cnv_clusters),                          # Shattered / fragmented localized repeat clusters
        "parameters": {"k": pargs.ksize, "min": pargs.min, "layout_mode": pargs.layout_mode},
        "block_manifest": list(block_ids),
        "contig_map": contig_map,
        "synteny_tree": gmaker.compute_synteny_tree()
    }

    # Trigger the TSV exports alongside the main GEXF/GFA while pg_graph attributes are still native sets/dicts
    if isinstance(pargs.output, str):
        gmaker.write_reports(pargs.output)

    graph_to_write = gmaker.pg_graph
    if not pargs.gexf_directed:
        logging.warning("Converting to undirected graph for GEXF UI compatibility")
        graph_to_write = gmaker.get_undirected_pg_graph()
    gmaker.serialize_graph_for_gexf(graph_to_write)
    
    if pargs.layout:
        full_gexf_capture = io.BytesIO()
        nx.readwrite.write_gexf(graph_to_write, full_gexf_capture)
        full_raw_gexf_str = full_gexf_capture.getvalue().decode('utf-8')

        use_decoupled_layout = (getattr(pargs, "layout_mode", "classic") == "decoupled")
        layout_graph = graph_to_write
        if use_decoupled_layout:
            layout_graph, n_cross_dec, n_chord_dec, n_virt_splices = gmaker.build_decoupled_layout_graph(graph_to_write)
            logging.warning(
                f"Layout Spring Decoupling: Withheld {n_cross_dec} cross-block edges and "
                f"{n_chord_dec} long-range short-circuit chords (+{n_virt_splices} virtual backbone continuity splices)."
            )
    
        # 1. Check if the user provided it via an environment variable (Great for HPC / module systems)
        layout_jar = os.environ.get('PANACONDA_LAYOUT_JAR')
        
        # 2. Check if it sits right next to the script in a flat /bin directory
        if not layout_jar:
            flat_bin_path = os.path.join(os.path.dirname(os.path.realpath(__file__)), "gexf_layout.jar")
            if os.path.exists(flat_bin_path):
                layout_jar = flat_bin_path
        layout_cmd=""        
        # 3. Fallback to the legacy submodule path
        if not layout_jar:
            layout_jar = os.path.join(os.path.dirname(os.path.realpath(__file__)), "layout", "pangenome_layout", "bin", "gexf_layout.jar")

        if not os.path.exists(layout_jar):
            logging.error(f"Layout failed: Cannot find gexf_layout.jar at {layout_jar}.")
            logging.error("Please set the PANACONDA_LAYOUT_JAR environment variable to the correct path.")
            # Gracefully save the un-laid-out FULL graph instead of crashing
            raw_gexf_output = full_raw_gexf_str
        else:
            logging.warning(f"Using layout jar at: {layout_jar}")
            layout_cmd = ["java", "-jar", layout_jar]
            logging.warning("laying out graph")
            logging.warning(" ".join(layout_cmd))

            if use_decoupled_layout:
                per_comp_out = gmaker.run_decoupled_component_layouts(
                    graph_to_write,
                    layout_graph,
                    full_raw_gexf_str,
                    layout_cmd,
                )
                if per_comp_out:
                    raw_gexf_output = per_comp_out
                else:
                    raw_gexf_output = full_raw_gexf_str
            else:
                # Classic coupled layout: single pass over the complete graph
                classic_threads = max(1, min(4, gmaker.detect_effective_cpus()))
                classic_cmd = [layout_cmd[0], f"-Dpanaconda.threads={classic_threads}"] + layout_cmd[1:]
                p = Popen(classic_cmd, stdout=PIPE, stdin=PIPE, stderr=PIPE, text=True)
                raw_gexf_output, err = p.communicate(input=full_raw_gexf_str)
                if err and err.strip():
                    logging.warning("--- Layout Algorithm STDERR ---")
                    logging.warning(err.strip())
                    logging.warning("-------------------------------")
                if p.returncode != 0:
                    logging.error(f"Layout algorithm failed with return code {p.returncode}")
                    if not raw_gexf_output:
                        raw_gexf_output = full_raw_gexf_str
                
    else:
        # If not using layout, intercept NetworkX bytes buffer to ensure clean JSON
        gexf_capture = io.BytesIO()
        nx.readwrite.write_gexf(graph_to_write, gexf_capture)
        
        raw_gexf_output = gexf_capture.getvalue().decode('utf-8')

    summary_json = json.dumps(summary_dict)
    summary_xml = f"    <summary>{summary_json}</summary>\n  "
    
    # Inject directly into the <meta> block (no regex cleaning needed on summary_xml)
    augmented_gexf = re.sub(r'</meta>', f'{summary_xml}</meta>', raw_gexf_output)  

    if isinstance(pargs.output, str):
        with open(pargs.output, 'w') as f:
            f.write(augmented_gexf)
    else:
        pargs.output.write(augmented_gexf)

    if pargs.order_contigs != "none":
        unsorted_file = pargs.contig_output+".unsorted"
        gmaker.write_contigs(pargs.contig_output, unsorted_file)

    
if __name__ == "__main__":
    start_time = time.time()
    main()
    sys.stderr.write(("--- %s seconds ---" % (time.time() - start_time))+"\n")
