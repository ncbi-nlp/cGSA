import tiktoken
import time
from tqdm import tqdm

import openai
openai.api_type = "azure"
openai.api_base = "************************"
openai.api_version = "***********************"
openai.api_key = "************************************"  # Replace with your own OpenAI API Key

MAX_TOKENS = 127900 #3996
encoding = tiktoken.encoding_for_model("gpt-4o")

class scoring:
    
    def __init__(self, pathways, context, topic):
        self.pathways = pathways
        self.topic = topic
        self.context = context
    
    system = "You are an efficient assistant for a biologist to evaluate the relevance between a pathway and the background context."

    def get_prompt(self, pathways, abstract):
        return f"""
        I have obtained the significant pathway of a list of genes. Here it is: #\n{pathways}\n#
        write a critical analysis for the pathway to explore its relevance to the background topic.
        Here is the background topic: #\n{self.context}\n#. 
        
        After completing your analysis, assign a relevance score (with two decimal places) to the pathway based on the given topic.
        Notice that this score helps gauge how much does the pathway functions and their corresponding genes be related to the background context.
        This score should range in [0.00, 10.00]. A score of 0.00 indicates the lowest relevance possibility, while 10.00 reflects the highest relevance possibility. 
        The moderate relevance score should be set to 6.00.
        
        This score should be based on the comprehensive consideration of the following steps:
        1. Understand the background topic and identify all explicit and implicit biological mechanisms relevant to it.
        2. Analyze the pathway’s functional roles by examining all functions represented within the pathway that relate to any mechanisms of the background topic, and assess the significance of these functions.
        3. Review the strong evidence in the provided articles (if available) and evaluate the strength of associations between the background topic and the pathway.
        4. Identify all potential functional associations between the pathway and the background topic, and quantify how relevant these associations are.
        Only give a float number of score, and don't generate any other analysis texts.

        After giving the score, you should also provide a comprehensive and informative analysis explaining how the proposed pathway is related to the background topic.
        There are some retrieved PubMed articles to help you draft the analysis report for associations between the pathway and the background topic. You must explicitly cite the correct PMIDs whenever you reference conclusions from the provided articles. Use the citation format: “<conclusion> (PMID: xxx)”. If no PubMed articles, write an insightful analysis based on your biological knowledge.
        Here are the articles: #\n{abstract}\n#
        """
    
    instruction = f"""
        If there are any important genes in pathway that are known to be invloved in the background topic, you should increase the confidence score. 
        Otherwise, you should retain the original confidence score and don't mention the gene relevance in the analysis. 
        The indirect relevance should be considered as moderate relevance.
        Don't change the pathway names anytime.
        Return the pathways with starting the guidance word "Phenotype:". 
        Start the confidence score with the message "Significant:"
        Start the analysis with the message "Analysis:". The contents in "Analysis:" can not contain the "#&&#" characters.
        You must use "#&&#" to connect contents in "Phenotype:", "Significant:" and "Analysis:".
    """ 

    style = f"""
        Organize the results in the below format.
        Phenotype: <proposed biological pathway name> #&&# Significant: <confidence score> #&&# Analysis: <comprehensive analysis>
    """ 

    def phenotype_exploration(self, pathway, PMD):
        prompt = self.get_prompt(pathway, PMD) + self.style + self.instruction
        tokens = encoding.encode(prompt)
        narrow_prompt = encoding.decode(tokens[:MAX_TOKENS]) 
        message = [
            {"role": "system", "content": self.system},
            {"role": "user", "content": narrow_prompt}
        ]
        time.sleep(2)
        output = openai.ChatCompletion.create(
            engine="gpt-4o",
            messages=message,
            temperature=0,
        )
        output = output.choices[0]["message"]["content"]
        
        return output
        
    def main(self):
        respond = []
        for value in tqdm(self.pathways):
            p = value["Phenotype"]
            g = value["Genes"]
            c = value["Candidate"]
            o_ptw = value["Pathway"]
            ptw = f"The pathway name is #{p}# , containing the following genes (separeted by comma): #{g}# ."
            try:
                PubMed = get_pubmed_abstracts(p, self.topic)
            except:
                PubMed = f"No PubMed articles available."
        
            response = self.phenotype_exploration(ptw, PubMed)
            response = response.replace("\n\n", "\n")
            for term in response.split("\n"):
                try:
                    res_pheno = term.split("#&&#")[0].split("Phenotype: ")[-1].replace("*", "").strip()
                    res_sgnif = term.split("#&&#")[1].split("Significant: ")[-1].replace("*", "").strip()
                    res_analy = term.split("#&&#")[2].split("Analysis: ")[-1].replace("*", "").strip()
                    phenotype = {"Phenotype": res_pheno, "Significant": float(res_sgnif), "Genes":g, "Candidate":c, "Analysis": res_analy,  "Pathway":o_ptw}
                    
                    respond.append(phenotype)
                    
                except:
                    continue
                
        sorted_respond = sorted(respond, key=lambda item: float(item.get("Significant", 0)), reverse=True)
        return sorted_respond