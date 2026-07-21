'''
Created on 22 juin 2026

@author: eye
'''
from lmtanalysis.FileUtil import getFilesToProcess,\
    getJsonFilesWithSpecificNameToProcess
import sqlite3
from lmtanalysis.Animal import AnimalPool
from lmtanalysis.Util import getStartTestPhase
from lmtanalysis.Measure import oneMinute
from lmtanalysis.Event import EventTimeLine
import json
import os
import pandas as pd
from LMT.USV2.importer.vocThresholdsUtil import *

def filterVocEventInTimelineDs( vocTimeLine ):
    #filter voc based on DeepSqueak detections
    vocToRemove = []
    
    for vocEvent in vocTimeLine.eventList:
        if vocEvent.metadata["principalFrequencyKHz"] < 50000:
            vocToRemove.append( vocEvent )
    
    for vocEvent in vocToRemove:
        vocTimeLine.eventList.remove(vocEvent)
        
def getCallTypeFromAcousticVariablesDeepSqueak(vocEvent):
    callType = "NA"
    
    if vocEvent.metadata["durationMs"] < VOC_DURATION_LOW:
        callType = "short"
    elif (vocEvent.metadata["durationMs"] >= VOC_DURATION_LOW) & (vocEvent.metadata["durationMs"] < VOC_DURATION_HIGH):
        if vocEvent.metadata["deltaFrequencyKHz"] < VOC_FQ_RANGE_LOW/1000:
            if vocEvent.metadata["lowFrequencyKHz"] < VOC_MIN_FREQUENCY/1000:
                callType = "medium-flat-low"
            else:
                callType = "medium-flat-high"
        elif (vocEvent.metadata["deltaFrequencyKHz"] >= VOC_FQ_RANGE_LOW/1000) & (vocEvent.metadata["deltaFrequencyKHz"] < VOC_FQ_RANGE_HIGH/1000):
            if vocEvent.metadata["lowFrequencyKHz"] < VOC_MIN_FREQUENCY/1000:
                callType = "medium-medium-low"
            else:
                callType = "medium-medium-high"
        elif vocEvent.metadata["deltaFrequencyKHz"] >= VOC_FQ_RANGE_HIGH/1000:
            if vocEvent.metadata["lowFrequencyKHz"] < VOC_MIN_FREQUENCY/1000:
                callType = "medium-modulated-low"
            else:
                callType = "medium-modulated-high"
            
    elif vocEvent.metadata["durationMs"] > VOC_DURATION_HIGH:
        if vocEvent.metadata["deltaFrequencyKHz"] < VOC_FQ_RANGE_LOW/1000:
            if vocEvent.metadata["lowFrequencyKHz"] < VOC_MIN_FREQUENCY/1000:
                callType = "long-flat-low"
            else:
                callType = "long-flat-high"
        elif (vocEvent.metadata["deltaFrequencyKHz"] >= VOC_FQ_RANGE_LOW/1000) & (vocEvent.metadata["deltaFrequencyKHz"] < VOC_FQ_RANGE_HIGH/1000):
            if vocEvent.metadata["lowFrequencyKHz"] < VOC_MIN_FREQUENCY/1000:
                callType = "long-medium-low"
            else:
                callType = "long-medium-high"
        elif vocEvent.metadata["deltaFrequencyKHz"] >= VOC_FQ_RANGE_HIGH/1000:
            if vocEvent.metadata["lowFrequencyKHz"] < VOC_MIN_FREQUENCY/1000:
                callType = "long-modulated-low"
            else:
                callType = "long-modulated-high"
            
    return callType

if __name__ == '__main__':
    
    #acoustic variables specific to DeepSqueak
    acousticVariablesDS = ["durationMs", "label", "accepted", "score",  "principalFrequencyKHz", 
    "lowFrequencyKHz", "highFrequencyKHz", "deltaFrequencyKHz", 
    "frequencyStandardDeviationKHz", "slopeKHz", "sinuosity", "meanPower", 
    "tonality", "peakFrequencyKHz"]
    
    #strainList = ["A195T-B6", "B6-KO", "B6-KD"] #to be adjusted depending on the names you choose in the database
    #genotypeList = ["wt-B6", "mutant-B6"] #to be adjusted depending on the names you choose in the database
    
    strainList = ["B6C3B17q21.31-B6C3B17q21.31"]
    genotypeList = ["Del/+-Del/+", "wt-wt"]
    
    while True:

        question = "Do you want to:"
        question += "\n\t [1] extract acoustic variables analysed with DeepSqueak (save json file)?"
        question += "\n\t [2] extract acoustic variables for all experiments in a csv file (on previously saved json files)?"
        question += "\n"
        answer = input(question)
        
        if answer == "1":
            """ extract the acoustic features of USVs """
            durationExp = 60*oneMinute #to be adjusted depending on your analysis
            
            #select files for analyses
            files = getFilesToProcess()
            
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
            colNames = ["sex", "strain", "genotype", "pair"] + acousticVariablesDS
            for col in colNames:
                dataDf[col] = []
                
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
                
                #initialise the data list for the specific file:
                data[strainFile][sexFile][genotypeFile][pairFile] = {}
                for variable in acousticVariablesDS:
                    data[strainFile][sexFile][genotypeFile][pairFile][variable] = []
                
                #upload the voc timeline:
                vocTimeLine = EventTimeLine( connection, "Voc DS", minFrame = tmin, maxFrame = tmax, loadEventIndependently = True )
                print("voc events: ", len(vocTimeLine.eventList))
                
                #filter voc timelines:
                filterVocEventInTimelineDs( vocTimeLine )
                print("Nb of voc events after filtering: ", len(vocTimeLine.eventList))
                
                #extract the acoustic features of each vocalisation:
                for vocEvent in vocTimeLine.getEventList():
                    dataDf['sex'].append(sexFile)
                    dataDf['genotype'].append(genotypeFile)
                    dataDf['pair'].append(pairFile)
                    dataDf['strain'].append(strainFile)
                    for variable in acousticVariablesDS:
                        if variable == "callType":
                            vocEvent.metadata["callType"] = getCallTypeFromAcousticVariablesDeepSqueak(vocEvent)
                        data[strainFile][sexFile][genotypeFile][pairFile][variable].append( vocEvent.metadata[variable] )
                        dataDf[variable].append(vocEvent.metadata[variable])
    
                #Create a json file to store the computation for each database
                with open(f"{head}/{tail[0:-4]}_DeepSqueak_acousticAnalysisDf.json", 'w') as fp:
                    json.dump( dataDf, fp, indent=4 )
                with open(f"{head}/{tail[0:-4]}_DeepSqueak_acousticAnalysis.json", 'w') as fp:
                    json.dump( data, fp, indent=4 )
                print("json file with acoustic measurements created.")
    
            break
        
        if answer == "2":
            """ extract the acoustic features of USVs for all experiments"""
            #select json files to process
            files = getJsonFilesWithSpecificNameToProcess("DeepSqueak_acousticAnalysisDf")
            
            #initiate a general dictionary to store results
            generalDic = {}
            colNames = ["sex", "strain", "genotype", "pair"] + acousticVariablesDS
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
            generalDf.to_csv("deepSqueak_acoustic_analysis.csv", index=False)
            
            break
            
            
    print("Job done.")            