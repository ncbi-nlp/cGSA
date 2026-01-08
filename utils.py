import re
import json
import requests
import time
from rapidfuzz import fuzz
from collections import defaultdict
from xml.etree import ElementTree

def _tokens(s: str):
    # lowercase alphanumeric tokens
    return re.findall(r"\w+", s.lower())

def _longest_contiguous_match(q_tokens, l_tokens):
    """
    Longest contiguous subsequence of q_tokens that appears in order in l_tokens.
    Returns length (int).
    """
    q_len, l_len = len(q_tokens), len(l_tokens)
    best = 0
    # build all windows in q and try to find them in l
    for i in range(q_len):
        for j in range(i, q_len):
            span = q_tokens[i:j+1]
            # scan label for contiguous match of span
            for k in range(0, l_len - len(span) + 1):
                if l_tokens[k:k+len(span)] == span:
                    best = max(best, len(span))
                    break
    return best

def match_best_label(input_str, database, threshold=70,
                     w_ratio=0.6, w_coverage=0.3, w_contig=0.1):
    """
    Choose the single best candidate from `database` for `input_str`.

    Score = 0.6*WRatio + 0.3*(coverage*100) + 0.1*(contiguity*100),
    where
      - WRatio = fuzz.WRatio(query, candidate) in [0,100]
      - coverage = (# of distinct query tokens found in candidate tokens) / (# query tokens)
      - contiguity = (length of longest contiguous run of query tokens in candidate) / (# query tokens)

    Args:
      input_str: e.g., "liver cancer"
      database: list of candidate strings
      threshold: min composite score (0..100) to accept a match
      w_*: weights for components; must sum to 1.0

    Returns:
      Best matching label (str) or "" if no candidate meets threshold.
    """
    if not database:
        return ""

    q_tokens = _tokens(input_str)
    if not q_tokens:
        return ""

    # deduplicate query tokens for coverage computation
    q_set = set(q_tokens)

    best_label, best_score = "", -1.0

    for cand in database:
        cand_tokens = _tokens(cand)
        c_set = set(cand_tokens)

        # 1) global fuzzy similarity robust to length differences
        s_wr = fuzz.WRatio(input_str, cand)  # 0..100

        # 2) coverage of the query tokens by candidate tokens
        covered = len(q_set & c_set) / len(q_set)

        # 3) contiguity bonus (order-aware)
        contig_len = _longest_contiguous_match(q_tokens, cand_tokens)
        contig = contig_len / len(q_tokens)

        score = w_ratio * s_wr + w_coverage * (covered * 100.0) + w_contig * (contig * 100.0)

        if score > best_score:
            best_score = score
            best_label = cand

    return best_label if best_score >= threshold else ""


def unify_pathways(records):
    # for pmc_id, records in data.items():
    phenotype_dict = defaultdict(list)
    
    # Group records by phenotype
    for record in records:
        phenotype_dict[record['Phenotype'].title()].append(record)
    
    # Merge records with the same phenotype
    merged_records = []
    for phenotype, rec_list in phenotype_dict.items():
        if len(rec_list) > 1:
            merged_genes = set()
            merged_candidates = set()
            merged_pathways = set()
            
            for rec in rec_list:
                merged_genes.update(rec['Genes'].split(','))
                merged_candidates.update(rec['Candidate'].split(','))
                
                # Handle Pathway as a list of dictionaries
                for pathway in rec['Pathway']:
                    # Convert the dictionary to a string or extract a unique identifier
                    merged_pathways.add(json.dumps(pathway, sort_keys=True))  # Use JSON serialization for consistency
            
            merged_record = rec_list[0].copy()
            merged_record['Genes'] = ','.join(sorted(merged_genes))
            merged_record['Candidate'] = ','.join(sorted(merged_candidates))
            merged_record['Pathway'] = [json.loads(p) for p in sorted(merged_pathways)]  # Convert back to dictionaries
            merged_records.append(merged_record)
        else:
            merged_records.append(rec_list[0])
    return merged_records


def query_ols_by_name(term_name):
        PREFERRED_OLS_ONTOLOGIES = ["GO", "MSIGDB", "REACTOME", "PW", "WP"]
        url = f"https://www.ebi.ac.uk/ols4/api/search?q={term_name}&queryFields=label"
        res = requests.get(url).json()

        if res["response"]["numFound"] == 0:
            return f"No similar function available", f"No definition available"

        docs = res["response"]["docs"]

        # choose preferred ontology if possible
        chosen = None
        for d in docs:
            if d.get("ontology_prefix") in PREFERRED_OLS_ONTOLOGIES:
                chosen = d
                break

        if chosen is None:
            chosen = docs[0]

        label = chosen.get("label")
        desc = chosen.get("description")
        if isinstance(desc, list) and len(desc) > 0:
            definition = desc[0]
        else:
            definition = "No definition available"

        return  label, definition
    
def query_summary_by_gene(gene_name, species):
    
    mapping = {
        "10090": "mouse",
        "9606": "human"
    }
    
    base_url_search = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    base_url_summary = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
    term = gene_name + " AND " + mapping[str(species)]
    search_params = {
        "db": "gene",
        "term": term,
        "retmode": "json",
        "sort": "relevance"
    }
    
    time.sleep(1)
    search_response = requests.get(base_url_search, params=search_params)
    gene_id = search_response.json().get('esearchresult', {}).get('idlist', [])

    if gene_id:
        # Fetch summaries for the found gene IDs
        summary_params = {
            "db": "gene",
            "id": gene_id[0],
            "retmode": "json",
            "sort": "relevance"
        }
        try:
            summary_response = requests.get(base_url_summary, params=summary_params)
            gene_summaries = summary_response.json().get('result', {})[gene_id[0]]
            gene_summaries.pop('locationhist')
            return gene_summaries["summary"]
        except:
            return f"No gene summary."

    else:
        return f"No gene summary."
    
    
def get_pubmed_abstracts(pathway, topic, limit=3):
    base_url_pubmed = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
    search_url = f"{base_url_pubmed}/esearch.fcgi"
    fetch_url = f"{base_url_pubmed}/efetch.fcgi"
    term = f"\"{pathway}\" AND \"{topic}\""
    search_params = {
        "db": "pubmed",
        "term": term,
        "retmode": "xml",
        "retmax": str(limit),
        "sort": "relevance"
    }
    
    time.sleep(0.5)
    search_response = requests.get(search_url, params=search_params)
    try:
        search_results = ElementTree.fromstring(search_response.content)
        id_list = [str(id_tag.text) for id_tag in search_results.findall('.//Id') if id_tag.text]
    except ElementTree.ParseError as e:
        return {}
    
    if not id_list:
        return {}
    
    fetch_params = {
        "db": "pubmed",
        "id": ",".join(id_list),
        "retmode": "xml"
    }
    fetch_response = requests.get(fetch_url, params=fetch_params)
    
    try:
        articles = ElementTree.fromstring(fetch_response.content)
    except ElementTree.ParseError as e:
        return {}

    results = {}
    for article in articles.findall('.//PubmedArticle'):
        pmid_elem = article.find('.//PMID')
        if pmid_elem is None:
            continue
        pmid = pmid_elem.text

        abstract_elems = article.findall('.//Abstract/AbstractText')
        abstract_text = ""
        if abstract_elems:
            for elem in abstract_elems:
                section_text = elem.text if elem.text else ""
                label = elem.attrib.get('Label')
                if label:
                    abstract_text += f"{label}: {section_text}\n"
                else:
                    abstract_text += f"{section_text}\n"
            abstract_text = abstract_text.strip()
            
        if abstract_text:
            results[f"PMID:{str(pmid)}"] = abstract_text
        else:
            continue

    return results if len(results) > 0 else {}

