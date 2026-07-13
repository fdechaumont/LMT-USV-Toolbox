'''
Created on 23 juil. 2019

@author: Fab
'''
from lmtanalysis.Event import Event
import numpy as np
from LMT.USV2.importer.vocThresholdsUtil import *



class Voc:
    '''
    a Voc class that store voc quantification
    '''

    def __init__(self ):
        '''
        Constructor
        '''
        self.startFrame = None
        self.endFrame = None
        
        self.vocNumber = np.nan
        self.nbPoint = np.nan
        self.startOffsetMs = np.nan
        self.durationMs = np.nan
        self.frequencyDynamicHz = np.nan
        self.startFrequencyHz = np.nan    
        self.endFrequencyHz = np.nan
        self.diffStartEndFrequencyHz = np.nan    
        self.meanFrequencyHz = np.nan
        self.frequencyTVHz = np.nan
        self.meanFrequencyTVHz = np.nan
        self.linearityIndex = np.nan
        self.meanPower = np.nan
        self.nbModulation = np.nan
        self.nbPtHarmonics = np.nan 
        self.nbJump = np.nan
        self.isModulated = False
        self.isShort = False
        self.isUpward = False
        self.isDownward = False
        self.minFrequency = np.nan
        self.maxFrequency = np.nan
        self.peakPower = np.nan
        self.peakFrequency = np.nan
        self.minPower = np.nan
        self.isInBadRepeat = False
        self.fileName = ""
        
        self.label = ""
        self.accepted = False
        self.score = np.nan
        self.principalFrequencyKHz = np.nan
        self.lowFrequencyKHz = np.nan
        self.highFrequencyKHz = np.nan
        self.deltaFrequencyKHz = np.nan
        self.frequencyStandardDeviationKHz = np.nan
        self.slopeKHz = np.nan
        self.sinuosity = np.nan
        self.meanPower = np.nan
        self.tonality = np.nan
        self.peakFrequencyKHz = np.nan
        
        self.maxFrequency = np.nan
        self.maxAmplitude = np.nan
        self.meanPeakFrequency = np.nan
        self.cvFrequency = np.nan
        
        self.callType = ""
        
        
    def setStartFrame(self,startFrame):
        self.startFrame = startFrame
        self.endFrame = int( startFrame + self.durationMs/33.3 )
    
    def getAsEvent(self):
        if self.startFrame == None:
            return None
        if self.endFrame == None:
            return None
        event = Event( self.startFrame , self.endFrame )
        
        event.metadata["vocNumber"] = self.vocNumber 
        event.metadata["nbPoint"] = self.nbPoint
        event.metadata["startOffsetMs"] = self.startOffsetMs
        event.metadata["durationMs"] = self.durationMs        
        event.metadata["frequencyDynamicHz"] = self.frequencyDynamicHz
        event.metadata["startFrequencyHz"] = self.startFrequencyHz
        event.metadata["endFrequencyHz"] = self.endFrequencyHz
        event.metadata["diffStartEndFrequencyHz"] = self.diffStartEndFrequencyHz
        event.metadata["meanFrequencyHz"] = self.meanFrequencyHz
        event.metadata["frequencyTVHz"] = self.frequencyTVHz        
        event.metadata["meanFrequencyTVHz"] = self.meanFrequencyTVHz
        event.metadata["linearityIndex"] = self.linearityIndex
        event.metadata["meanPower"] = self.meanPower
        event.metadata["nbModulation"] = self.nbModulation
        event.metadata["nbPtHarmonics"] = self.nbPtHarmonics
        event.metadata["nbJump"] = self.nbJump
        event.metadata["isModulated"] = self.isModulated
        event.metadata["isShort"] = self.isShort
        event.metadata["isUpward"] = self.isUpward
        event.metadata["isDownward"] = self.isDownward
        event.metadata["minFrequency"] = self.minFrequency
        event.metadata["maxFrequency"] = self.maxFrequency
        event.metadata["peakPower"] = self.peakPower
        event.metadata["peakFrequency"] = self.peakFrequency
        event.metadata["minPower"] = self.minPower
        event.metadata["isInBadRepeat"] = self.isInBadRepeat
        event.metadata["fileName"] = self.fileName
        event.metadata["label"] = self.label
        event.metadata["accepted"] = self.accepted
        event.metadata["score"] = self.score
        event.metadata["principalFrequencyKHz"] = self.principalFrequencyKHz
        event.metadata["lowFrequencyKHz"] = self.lowFrequencyKHz
        event.metadata["highFrequencyKHz"] = self.highFrequencyKHz
        event.metadata["deltaFrequencyKHz"] = self.deltaFrequencyKHz
        event.metadata["frequencyStandardDeviationKHz"] = self.frequencyStandardDeviationKHz
        event.metadata["slopeKHz"] = self.slopeKHz
        event.metadata["sinuosity"] = self.sinuosity
        event.metadata["meanPower"] = self.meanPower
        event.metadata["tonality"] = self.tonality
        event.metadata["peakFrequencyKHz"] = self.peakFrequencyKHz
        event.metadata["maxFrequency"] = self.maxFrequency
        event.metadata["maxAmplitude"] = self.maxAmplitude
        event.metadata["meanPeakFrequency"] = self.meanPeakFrequency
        event.metadata["cvFrequency"] = self.cvFrequency
        event.metadata["callType"] = self.callType
        
        return event
    
    def determineCallTypeTB(self):
        callType = ""
        if ( self.durationMs < MIN_DURATION_USV ) & ( self.frequencyDynamicHz < MIN_FREQ_DYNAMIC ) & ( self.nbModulation == MIN_NB_MODULATIONS ) & ( self.nbJump == MIN_NB_JUMPS ):
            callType = "short"
        if ( self.durationMs >= MIN_DURATION_USV ) & ( self.frequencyDynamicHz < MIN_FREQ_DYNAMIC ) & ( self.nbModulation == MIN_NB_MODULATIONS ) & ( self.nbJump == MIN_NB_JUMPS ):
            callType = "longSimple"
        if ( self.durationMs < MIN_DURATION_USV ) & ( self.frequencyDynamicHz >= MIN_FREQ_DYNAMIC ) & ( self.nbModulation == MIN_NB_MODULATIONS ) & ( self.nbJump == MIN_NB_JUMPS ):
            callType = "shortModulated"
        if ( self.durationMs >= MIN_DURATION_USV ) & ( self.durationMs < MID_DURATION_USV ) & ( self.frequencyDynamicHz >= MIN_FREQ_DYNAMIC ) & ( self.nbModulation > MIN_NB_MODULATIONS ) & ( self.nbJump == MIN_NB_JUMPS ):
            callType = "midModulated"
        if ( self.durationMs >= MID_DURATION_USV ) & ( self.frequencyDynamicHz >= MIN_FREQ_DYNAMIC ) & ( self.nbModulation > MIN_NB_MODULATIONS ) & ( self.nbJump == MIN_NB_JUMPS ):
            callType = "longModulated"
        if ( self.durationMs >= MIN_DURATION_USV ) & ( self.durationMs < MID_DURATION_USV ) & ( self.frequencyDynamicHz >= MIN_FREQ_DYNAMIC ) & ( self.nbModulation > MIN_NB_MODULATIONS ) & ( self.nbJump > MIN_NB_JUMPS ):
            callType = "jumpsMidModulation"
        if ( self.durationMs >= MID_DURATION_USV ) & ( self.frequencyDynamicHz >= MIN_FREQ_DYNAMIC ) & (self.minFrequency < MIN_FREQ_THRESHOLD) & ( self.nbJump > MIN_NB_JUMPS ):
            callType = "jumpsLowLongModulation"
        if ( self.durationMs >= MID_DURATION_USV ) & ( self.frequencyDynamicHz >= MIN_FREQ_DYNAMIC ) & (self.minFrequency >= MIN_FREQ_THRESHOLD) & ( self.nbJump > MIN_NB_JUMPS ):
            callType = "jumpsHighLongModulation"
        return callType
    
    def determineCallTypeDS(self):
        callType = ""
        if ( self.durationMs < MIN_DURATION_USV ) & ( self.deltaFrequencyKHz < MIN_FREQ_DYNAMIC/1000 ) & ( self.sinuosity < SINUOSITY ):
            callType = "short"
        if ( self.durationMs >= MIN_DURATION_USV ) & ( self.deltaFrequencyKHz < MIN_FREQ_DYNAMIC/1000 ) & ( self.sinuosity == SINUOSITY ) & ( self.tonality >= TONALITY ):
            callType = "longSimple"
        if ( self.durationMs < MIN_DURATION_USV ) & ( self.deltaFrequencyKHz >= MIN_FREQ_DYNAMIC/1000 ) & ( self.sinuosity == SINUOSITY ):
            callType = "shortModulated"
        if ( self.durationMs >= MIN_DURATION_USV ) & ( self.durationMs < MID_DURATION_USV ) & ( self.deltaFrequencyKHz >= MIN_FREQ_DYNAMIC/1000 ) & ( self.sinuosity > SINUOSITY ):
            callType = "midModulated"
        if ( self.durationMs >= MID_DURATION_USV ) & ( self.deltaFrequencyKHz >= MIN_FREQ_DYNAMIC/1000 ) & ( self.sinuosity > SINUOSITY ):
            callType = "longModulated"
        if ( self.durationMs >= MIN_DURATION_USV ) & ( self.durationMs < MID_DURATION_USV ) & ( self.deltaFrequencyKHz >= MIN_FREQ_DYNAMIC/1000 ) & ( self.sinuosity > SINUOSITY ):
            callType = "jumpsMidModulation"
        if ( self.durationMs >= MID_DURATION_USV ) & ( self.deltaFrequencyKHz >= MIN_FREQ_DYNAMIC/1000 ) & (self.lowFrequencyKHz < MIN_FREQ_THRESHOLD/1000):
            callType = "jumpsLowLongModulation"
        if ( self.durationMs >= MID_DURATION_USV ) & ( self.deltaFrequencyKHz >= MIN_FREQ_DYNAMIC/1000 ) & (self.lowFrequencyKHz >= MIN_FREQ_THRESHOLD/1000):
            callType = "jumpsHighLongModulation"
        return callType
                
                
    def __str__(self):
        tab="\t"
        text ="Voc number:" + tab + str( self.vocNumber ) + "\n"
        text ="number of point defined:" + tab + str( self.nbPoint ) + "\n"
        text+="Start offset:" +tab + str( self.startOffsetMs ) + " ms \n"
        text+="Duration:"+ tab + str( self.durationMs ) + " ms \n" 
        
        text+="Frequency dynamic:"+ tab + str( self.frequencyDynamicHz ) + " Hz \n" 
        text+="Start Frequency:"+ tab + str( self.startFrequencyHz ) + " Hz \n" 
        text+="End Frequency:"+ tab + str( self.endFrequencyHz ) + " Hz \n" 
        text+="Mean Frequency:"+ tab + str( self.meanFrequencyHz ) + " Hz \n" 

        text+="Frequency total variation:"+ tab + str( self.frequencyTVHz ) + " Hz \n" 
        text+="Mean Frequency TV:"+ tab + str( self.meanFrequencyTVHz ) + " Hz \n" 
        
        text+="Linearity index:"+ tab + str( self.linearityIndex ) + " \n" 
        text+="mean power:"+ tab + str( self.meanPower ) + " \n" 

        text+="Number of modulation:"+ tab + str( self.nbModulation ) + " \n" 
        text+="Number of harmonics points:"+ tab + str( self.nbPtHarmonics ) + " \n" 
        text+="Number of jumps:"+ tab + str( self.nbJump ) + " \n" 
        text+="isModulated:"+ tab + str( self.isModulated ) + " \n" 
        text+="isShort:"+ tab + str( self.isShort ) + " \n" 
        text+="isUpward:"+ tab + str( self.isUpward ) + " \n" 
        text+="isDownward:"+ tab + str( self.isDownward ) + " \n" 
                    
        text+="minFrequency(Hz):"+ tab + str( self.minFrequency ) + " \n" 
        text+="maxFrequency(Hz):"+ tab + str( self.maxFrequency ) + " \n" 
        text+="peak power:"+ tab + str( self.peakPower ) + " \n" 
        text+="peak frequency(Hz):"+ tab + str( self.peakFrequency ) + " \n" 
    
        text+="min power:"+ tab + str( self.minPower ) + " \n" 
        text+="isInBadRepeat:"+ tab + str( self.isInBadRepeat ) + " \n" 
    
        text+="startFrame in experiment:"+ tab + str( self.startFrame ) + " \n" 
        text+="endFrame in experiment:"+ tab + str( self.endFrame ) + " \n"
        
        text+="filename:"+ tab + str( self.fileName ) + " \n"  
    
                    
    
        return text
        
    