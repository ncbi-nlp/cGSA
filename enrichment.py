import time
import requests
import json

morganism = {
    "10090": "mmusculus",
    "9606": "hsapiens"
}

class enrich:
    
    def __init__(self, genes, species, db, p_cutoff):
        self.genes = genes
        self.species = species
        self.db = db
        self.p_cutoff = p_cutoff
        
    def get_pathway_for_community(self, genes, species, databases):
        ENRICHR_URL_ADD = 'http://maayanlab.cloud/Enrichr/addList'
        payload = {
            'list': (None, '\n'.join(genes)),
            'description': (None, 'My gene set')
        }
        response_add = requests.post(ENRICHR_URL_ADD, files=payload)

        if not response_add.ok:
            raise Exception('Error adding list to Enrichr:', response_add.text)

        data = json.loads(response_add.text)
        list_id = data['userListId']
        d = {}
        for backgroundType in databases:
            time.sleep(1)
            try:
                ENRICHR_URL_RESULTS = f'http://maayanlab.cloud/Enrichr/enrich?userListId={list_id}&backgroundType={backgroundType}'
                response_results = requests.get(ENRICHR_URL_RESULTS)
                
                if not response_results.ok:
                    raise Exception('Error fetching pathway results:', response_results.text)
                pathway_data = response_results.json()[backgroundType]
     
                ## Pick top-k pathway from each database
                if int(species) == 9606:
                    for value in pathway_data:
                        d[value[1]] = [value[2],",".join(value[5]), backgroundType]
                if int(species) == 10090:
                    for value in pathway_data:
                        d[value[1]] = [value[2],",".join([i.title() for i in value[5]]), backgroundType]
            except Exception as E:
                print(E)
                continue

        pathway_analysis = []
        dic_sorted = dict(sorted(d.items(), key=lambda item: item[1][0]))
        for key, value in dic_sorted.items():
            if float(value[0]) < self.p_cutoff:
                pathway_analysis.append({"term": key, "p-value": value[0], "overlapping genes": value[1], "database": value[2]})

        return pathway_analysis
    
    
    def get_pathway_for_community_gprofiler(self, gene_set, species):
        url = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"
        headers = {'Content-Type': 'application/json'}
        organ = organism[str(species)]
        payload = {
            "organism": organ,
            "query": gene_set,
            "sources": [],
            "all_results": False,
            "user_threshold": self.p_cutoff
        }
        
        answer = []
        response = requests.post(url, headers=headers, data=json.dumps(payload))
        if response.status_code == 200:
            element = response.json()["result"]
            for dic in element:
                answer.append({"term":dic["name"], "p-value": dic["p_value"], "overlapping Size":dic["intersection_size"], "database":dic["source"]})
            return answer
        
        else:
            answer.append({"term":"None", "p-value":1.0, "overlapping Size":0, "database":"None"})
            return answer
                

    def main(self):
        enriched = self.get_pathway_for_community(self.genes, self.species, self.db)
        sorted_enriched = sorted(enriched, key=lambda x: x["p-value"])

        return sorted_enriched