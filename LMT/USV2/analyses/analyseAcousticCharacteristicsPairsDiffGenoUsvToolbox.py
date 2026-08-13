'''
Created on 22 juin 2026

@author: eye
'''
from lmtanalysis.FileUtil import getFilesToProcess,\
    getJsonFilesWithSpecificNameToProcess, extractPValueFromLMMResult
import sqlite3
from lmtanalysis.Animal import AnimalPool
from lmtanalysis.Util import getStartTestPhase, getStarsFromPvalues
from lmtanalysis.Measure import oneMinute
from lmtanalysis.Event import EventTimeLine
from LMT.USV2.importer.vocThresholdsUtil import *
from LMT.USV2.importer.Voc import *
import json
import os
import pandas as pd
from LMT.USV2.analyses.analyseAcousticCharacteristics import filterVocEventInTimeline
import matplotlib.pyplot as plt
import seaborn as sns
import scipy
import statsmodels.formula.api as smf


def getCallTypeFromAcousticVariablesUsvToolbox(vocEvent):
    callType = "NA"
    if vocEvent.metadata["durationMs"] < VOC_DURATION_LOW:
        callType = "short"
    elif (vocEvent.metadata["durationMs"] >= VOC_DURATION_LOW) & (vocEvent.metadata["durationMs"] < VOC_DURATION_HIGH):
        if vocEvent.metadata["frequencyDynamicHz"] < VOC_FQ_RANGE_LOW:
            if vocEvent.metadata["minFrequency"] < VOC_MIN_FREQUENCY:
                callType = "medium-flat-low"
            else:
                callType = "medium-flat-high"
        elif (vocEvent.metadata["frequencyDynamicHz"] >= VOC_FQ_RANGE_LOW) & (vocEvent.metadata["frequencyDynamicHz"] < VOC_FQ_RANGE_HIGH):
            if vocEvent.metadata["minFrequency"] < VOC_MIN_FREQUENCY:
                callType = "medium-medium-low"
            else:
                callType = "medium-medium-high"
        elif vocEvent.metadata["frequencyDynamicHz"] >= VOC_FQ_RANGE_HIGH:
            if vocEvent.metadata["minFrequency"] < VOC_MIN_FREQUENCY:
                callType = "medium-modulated-low"
            else:
                callType = "medium-modulated-high"
            
    elif vocEvent.metadata["durationMs"] > VOC_DURATION_HIGH:
        if vocEvent.metadata["frequencyDynamicHz"] < VOC_FQ_RANGE_LOW:
            if vocEvent.metadata["minFrequency"] < VOC_MIN_FREQUENCY:
                callType = "long-flat-low"
            else:
                callType = "long-flat-high"
        elif (vocEvent.metadata["frequencyDynamicHz"] >= VOC_FQ_RANGE_LOW) & (vocEvent.metadata["frequencyDynamicHz"] < VOC_FQ_RANGE_HIGH):
            if vocEvent.metadata["minFrequency"] < VOC_MIN_FREQUENCY:
                callType = "long-medium-low"
            else:
                callType = "long-medium-high"
        elif vocEvent.metadata["frequencyDynamicHz"] >= VOC_FQ_RANGE_HIGH:
            if vocEvent.metadata["minFrequency"] < VOC_MIN_FREQUENCY:
                callType = "long-modulated-low"
            else:
                callType = "long-modulated-high"
            
    return callType

        

if __name__ == '__main__':
    
    #acoustic variables specific to Usv Toolbox
    acousticVariablesShort = [ "durationMs", "startFrequencyHz", "endFrequencyHz", "diffStartEndFrequencyHz",
                         "peakFrequency", "meanFrequencyHz", "minFrequency", "maxFrequency", "frequencyDynamicHz", "frequencyTVHz", "linearityIndex",
                         "nbModulation", "nbJump", "peakPower", "meanPower", "minPower", "callType"
                   ]
    
    #strainList = ["A195T-B6", "B6-KO", "B6-KD"] #to be adjusted depending on the names you choose in the database
    #genotypeList = ["wt-B6", "mutant-B6"] #to be adjusted depending on the names you choose in the database
    
    #strainList = ["B6C3B17q21.31-B6C3B17q21.31"]
    #genotypeList = [ "wt-wt", "Del/+-Del/+"]
    
    strainList = ["Dlx5/6-Cre ; Dyrk1a cKO-Dlx5/6-Cre ; Dyrk1a cKO"]
    genotypeList = ["Baseline-DlxCre wt ; Dyrk1acKO/+", "Baseline-DlxCre Tg ; Dyrk1acKO/+"]
    
    palette = {genotypeList[0]: "steelblue", genotypeList[1]: "darkorange"}
    
    while True:

        question = "Do you want to:"
        question += "\n\t [1] extract acoustic variables analysed with USV Toolbox (save json file)?"
        question += "\n\t [2] extract acoustic variables for all experiments in a csv file (on previously saved json files)?"
        question += "\n\t [3] plot and analyse USV number, acoustic features and call types (on previously saved general csv file)?"
        question += "\n"
        answer = input(question)
        
        if answer == "1":
            """ extract the acoustic features of USVs """
            durationExp = 10*oneMinute #to be adjusted depending on your analysis
            
            #select files for analyses
            files = getFilesToProcess()
            
            
            nbVocDic = {"sex": [], "strain": [], "genotype": [], "pair": [], "nbVoc": []} 
            
            #extract data from files
            for file in files:
                head, tail = os.path.split(file)
                connection = sqlite3.connect(file)
                pool = AnimalPool()
                pool.loadAnimals(connection)
                #tmin = getStartTestPhase(pool) ######to be chosen according to experiment
                tmin = 0 ######to be chosen according to experiment
                tmax = tmin + durationExp
                
                strain0 = pool.animalDictionary[1].strain
                strain1 = pool.animalDictionary[2].strain
                strainPair = [strain0, strain1]
                strainPair.sort(reverse=False)
                strainFile = f"{strainPair[0]}-{strainPair[1]}"
                sex0 = pool.animalDictionary[1].sex
                sex1 = pool.animalDictionary[2].sex
                sexPair = [sex0, sex1]
                sexPair.sort(reverse=False)
                sexFile = f"{sexPair[0]}-{sexPair[1]}"
                geno0 = pool.animalDictionary[1].genotype
                geno1 = pool.animalDictionary[2].genotype
                genoPair = [geno0, geno1]
                genoPair.sort(reverse=False)
                genotypeFile = f"{genoPair[0]}-{genoPair[1]}"
                rfid1 = int(pool.animalDictionary[1].RFID[-7:])
                rfid2 = int(pool.animalDictionary[2].RFID[-7:])
                minRFID = min(rfid1, rfid2)
                maxRFID = max(rfid1, rfid2)
                pairFile = "{}-{}".format(minRFID, maxRFID)
                
                nbVocDic["sex"].append(sexFile)
                nbVocDic["strain"].append(strainFile)
                nbVocDic["genotype"].append(genotypeFile)
                nbVocDic["pair"].append(pairFile)
                
                #initialise the data list for the specific file:
                #initialize dictionary to store data in a dictionary
                data = {}
                
                for strain in strainList:
                    data[strain] = {}
                    for sex in ["male-female", "female-female"]:
                        data[strain][sex] = {}
                        for genotype in genotypeList:
                            data[strain][sex][genotype] = {}
                        
                            
                #initialise dictionary to be converted in dataframe
                dataDf = {}
                colNames = ["sex", "strain", "genotype", "pair"] + acousticVariablesShort
                for col in colNames:
                    dataDf[col] = []
                    
                data[strainFile][sexFile][genotypeFile][pairFile] = {}
                for variable in acousticVariablesShort:
                    data[strainFile][sexFile][genotypeFile][pairFile][variable] = []
                
                #upload the voc timeline:
                vocTimeLine = EventTimeLine( connection, "Voc", minFrame = tmin, maxFrame = tmax, loadEventIndependently = True )
                print("voc events: ", len(vocTimeLine.eventList))
                
                #filter voc timelines:
                filterVocEventInTimeline( vocTimeLine )
                print("Nb of voc events after filtering: ", len(vocTimeLine.eventList))
                nbVocDic["nbVoc"].append(len(vocTimeLine.eventList))
                
                #extract the acoustic features of each vocalisation:
                for vocEvent in vocTimeLine.getEventList():
                    dataDf['sex'].append(sexFile)
                    dataDf['genotype'].append(genotypeFile)
                    dataDf['pair'].append(pairFile)
                    dataDf['strain'].append(strainFile)
                    for variable in acousticVariablesShort:
                        if variable == "callType":
                            vocEvent.metadata["callType"] = getCallTypeFromAcousticVariablesUsvToolbox(vocEvent)
                           
                        data[strainFile][sexFile][genotypeFile][pairFile][variable].append( vocEvent.metadata[variable] )
                        dataDf[variable].append(vocEvent.metadata[variable])
                    
                
                #Create a json file to store the computation for each database
                with open(f"{head}/{tail[0:-7]}_usvToolbox_acousticAnalysisDf_{int(durationExp/oneMinute)}min.json", 'w') as fp:
                    json.dump( dataDf, fp, indent=4 )
                with open(f"{head}/{tail[0:-7]}_usvToolbox_acousticAnalysis_{int(durationExp/oneMinute)}min.json", 'w') as fp:
                    json.dump( data, fp, indent=4 )
                print("json file with acoustic measurements created.")
            
            #store the computation of the number of USVs for all files
            with open(f"usvToolbox_nbVoc_{int(durationExp/oneMinute)}min.json", 'w') as fp:
                json.dump( nbVocDic, fp, indent=4 )
            nbVocDf = pd.DataFrame(nbVocDic)
            nbVocDf.to_csv(f"usvToolbox_nbVoc_{int(durationExp/oneMinute)}min.csv", sep=",", index=False)
            
            break
        
        if answer == "2":
            """ extract the acoustic features of USVs for all experiments"""
            durationExp = "10"
            #select json files to process
            files = getJsonFilesWithSpecificNameToProcess(f"usvToolbox_acousticAnalysisDf_{durationExp}min")
            
            #initiate a general dictionary to store results
            generalDic = {}
            colNames = ["sex", "strain", "genotype", "pair"] + acousticVariablesShort
            for col in colNames:
                generalDic[col] = []
                
            for file in files:
                with open(file) as json_data:
                    fileData = json.load(json_data)
                #fill the general dictionary with the data from each individual file
                for col in colNames:
                    generalDic[col].extend( fileData[col] )
            
            #convert the general dictionary into a csv file containing all data from all databases
            generalDf = pd.DataFrame(generalDic)
            generalDf.to_csv(f"usvToolbox_acoustic_analysis_{durationExp}min.csv", sep=",", index=False)
            
            break
        
        if answer=="3":
            """
            plot and analyses USVs based on extracted data
            """
            durationExp="55"
            
            #plot and analyse the number of USVs emitted
            nbVocDf = pd.read_csv(f"usvToolbox_nbVoc_{durationExp}min.csv", sep=",")
            
            ncol=1
            nrow=1
            fig, axes = plt.subplots(nrows=nrow, ncols=ncol, figsize=(6*ncol, 3*nrow))
                      
            ax=axes
            ax.spines['top'].set_visible(False)
            ax.spines['right'].set_visible(False)
            sns.boxplot(nbVocDf,  y="nbVoc", hue="genotype", hue_order=genotypeList, palette=palette, ax=ax, legend=False, fliersize=0)
            sns.stripplot(nbVocDf, y="nbVoc", hue="genotype", hue_order=genotypeList, palette='dark:black', ax=ax, jitter=True, dodge=True, legend=False)
            ax.set_title("nb USVs", fontsize=12)
            ax.tick_params(axis="x", rotation=45)
            #ax.set_xticklabels(labels=ax.get_xticklabels(), rotation=45, fontsize=8)
            data0 = list(nbVocDf["nbVoc"].loc[nbVocDf["genotype"]==genotypeList[0]])
            data1 = list(nbVocDf["nbVoc"].loc[nbVocDf["genotype"]==genotypeList[1]])
            res = scipy.stats.mannwhitneyu(data0, data1, alternative="two-sided")
            
            print(f"###### Nb USVs {durationExp}min: U={res.statistic}, p={res.pvalue}")
            ax.text(x=0.5, y=0.90, s=getStarsFromPvalues(res.pvalue,numberOfTests=1), fontsize=20, ha='left', transform=ax.transAxes)
            
            fig.tight_layout()    
            fig.savefig( f"figure_nb_usv_{durationExp}min.png" ,dpi=300)
            plt.close( fig )
            
            
            #plot and analyse the acoustic features of USVs
            #select data to process
            df = pd.read_csv(f"usvToolbox_acoustic_analysis_{durationExp}min.csv", sep=",")
            acousticVariablesList = [ "durationMs", "startFrequencyHz", "endFrequencyHz", "diffStartEndFrequencyHz",
                         "peakFrequency", "meanFrequencyHz", "minFrequency", "maxFrequency", 
                         "frequencyDynamicHz", "frequencyTVHz", "nbModulation", "nbJump"]
            
            ncol=4
            nrow=3
            fig, axes = plt.subplots(nrows=nrow, ncols=ncol, figsize=(6*ncol, 3*nrow))
            col = 0
            row = 0
             
            for variable in acousticVariablesList:
                ax=axes[row][col]
                ax.spines['top'].set_visible(False)
                ax.spines['right'].set_visible(False)
                sns.boxplot(df,  y=variable, hue="genotype", hue_order=genotypeList, palette=palette, ax=ax, legend=False, fliersize=0)
                sns.stripplot(df, y=variable, hue="genotype", hue_order=genotypeList, palette='dark:black', ax=ax, jitter=True, dodge=True, legend=False)
                ax.set_title(variable, fontsize=12)
                ax.tick_params(axis="x", rotation=45)
                #ax.set_xticklabels(labels=ax.get_xticklabels(), rotation=45, fontsize=8)
                #linear mixed model
                try:
                    # create model: value as a function of genotype, with the factor of the cage:
                    model = smf.mixedlm(f"{variable} ~ genotype", df, groups=df["pair"])
                    # run model:
                    result = model.fit()
                    # print summary
                    print(result.summary())
                    p, sign = extractPValueFromLMMResult(result=result, keyword=genotypeList[0])
                    
                    print(f"###### {variable} {durationExp}min: sign={sign}, p={p}")
                    ax.text(x=0.5, y=0.90, s=getStarsFromPvalues(p, numberOfTests=1), fontsize=20, ha='left', transform=ax.transAxes)
                
                except:
                    print("#################")
                    print("Problem: not enough USVs recorded?!!!")
                    ax.text(x=0.5, y=0.90, s="NA", fontsize=20, ha='left', transform=ax.transAxes)
                    print("#################")
            
                if col<3:
                    col+=1
                    row=row
                else:
                    col=0
                    row+=1
        
            fig.tight_layout()    
            fig.savefig( f"figure_acoustic_variables_{durationExp}min.png" ,dpi=300)
            plt.close( fig )
            
            
            break
            
    print("Job done.")            