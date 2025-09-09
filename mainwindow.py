#Attributions:
#Integration Matplotlib to QTDesigner: https://yapayzekalabs.blogspot.com/2018/11/pyqt5-gui-qt-designer-matplotlib.html
#PyQt6 and QTDesigner tutotiral: https://www.pythonguis.com/pyqt6/
#

#General modules
import csv
import sys
import datetime
import numpy as np
import traceback
from cycler import cycler
import pandas as pd
from scipy.optimize import minimize
from scipy.optimize import curve_fit
from scipy.interpolate import UnivariateSpline, make_interp_spline

#Module to deal with files from the system
import os

#Modules for GUI
from PyQt6 import QtWidgets, uic
from PyQt6.QtCore import Qt, QRunnable, QThreadPool, pyqtSlot, pyqtSignal, QObject
from PyQt6 import QtWidgets
from PyQt6.QtWidgets import QApplication, QWidget, QCheckBox, QFileDialog, QDialog, QTreeWidgetItem, QTableWidgetItem
from PyQt6.QtGui import QDoubleValidator, QIntValidator

#Modules for plotting
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from matplotlib.ticker import MultipleLocator
import matplotlib.pyplot as plt
plt.ioff()
import matplotlib
matplotlib.use('agg')

import warnings
#warnings.simplefilter("ignore", UserWarning)

#Temporary variable
debugActivatedForDevelopment=False

#Variable to make all addresses relative
basedir = os.path.dirname(__file__)

#Make windows recognize this app in the correct group when it is distributed in an installer
try:
    from ctypes import windll  # Only exists on Windows.
    myappid = 'com.EMMARMpostprocess.v.0.1'
    windll.shell32.SetCurrentProcessExplicitAppUserModelID(myappid)
except ImportError:
    pass

class ttsp_mainWindow(QtWidgets.QMainWindow):

    def __init__(self, *args, **kwargs):
        super(ttsp_mainWindow, self).__init__(*args, **kwargs)
        #Attributes
        self.referenceCurve=None #This will store the identifier of the data series selected as reference for the superposition process
        self.rawSpline=None #Dictionary that will hold the smotthing spline object of each temperatures in the following format {f"{temperature:.1f}":[spline_storage, spline_loss]}
        self.rawDerivativeSpline=None #Dictionary that will hold the derivative of a smotthing spline object of each temperatures in the following format {f"{temperature:.1f}":[spline_storage.derivative(), spline_loss.derivative()]}
        self.fittingFunction=None #The function of the current fitting option chosen will be stored here in a 2 element list: the first element is the fitting for storage, the second for loss modulus
        self.fittingDerivativeFunction=None #The function of the current fitting option chosen will be stored here in a 2 element list: the first element is the fitting for storage, the second for loss modulus
        self.fittingParameters=None #Dictionary that will hold a the fitting parameters of each temperatures in the following format {f"{temperature:.1f}":[[popt_storage,pcov_storage], [popt_loss, pcov_loss], [popt_phase, pcov_phase]}
        self.temperaturesToPlot=None #Dictionary that will hold a mapping saying each temperatures should be plotted or not
        #self.fittingParameters_2ndPoly=None #Dictionary that will hold the curve fitting parameters obtained for the 2nd degree polynom fitting
        self.originalFrequencies=None #Frequencies originally in the test
        self.seriesHorizontalShift=None #This will be a dictionary following the format of fittingParameters, that will store the horizontal shifting factors
        self.seriesVerticalShift=None #This will be a dictionary following the format of fittingParameters, that will store the vertical shifting factors
        self.experimentalResults=None #This will be a dataframe that will hold the temperature & frequency sweep results
        self.availableTemperatures=None #This will accomodate a list of available experimental temperatures which might be useful during runtime
        
        self.absoluteMinimumShift=None
        self.absoluteMaximumShift=None

        #Load the UI Page
        uic.loadUi(os.path.join(basedir,'UI/mainwindow.ui'), self)
        self.treeWidget.setHeaderLabels(["Temperature"])
        #Define global properties with default values
        #These values may be used as reference for validating user inputs

        ## Left panel controls
        self.pushButton_openFilePathDialog_2.clicked.connect(self.openFilePathDialog)
        self.lineEdit_filePath_2.textChanged.connect(self.readResultFile)
        self.treeWidget.itemChanged.connect(self.handleCheckedTemperature)
        self.pushButton_updatePlot.clicked.connect(self.updatePlots)
        self.pushButton_runCurveFitting.clicked.connect(self.curveFitting)
        self.buttonGroup_curveFittingMethod.buttonClicked.connect(self.selectFittingMethod)

        #Central panel controls
        self.checkBox_showExperimentalPoints.stateChanged.connect(self.displayExperimentalResults)
        self.tabWidget.currentChanged.connect(self.tabChanged)

        ##Right panel controsl and signals
        self.label_horizontalShift.setText('Horizontal shift - <b>log(𝛼<sub>t</sub>)</b>')
        self.label_verticalShift.setText('Vertical shift - <b>log(β<sub>t</sub>)</b>')
        self.shiftingFactorsTable.setHorizontalHeaderLabels(["Temp.",'log(𝛼t)','log(βt)'])
        self.shiftingFactorsTable.setColumnCount(3)
        self.checkBox_startSuperposition.stateChanged.connect(self.enableHorizontalShiftControls)
        self.checkBox_verticalDisplacementReferenceCurve.stateChanged.connect(self.setVerticalDisplacementPerReferenceCurve) 
        self.comboBox_anchorCurve.currentIndexChanged.connect(self.anchorCurveSelected)
        self.comboBox_shiftingCurve.currentIndexChanged.connect(self.shiftingCurveSelected) 
        self.pushButton_applyManualShift.clicked.connect(self.applyManualShift)
        self.pushButton_resetShift.clicked.connect(self.resetShiftFactors)
        self.toolButton_verifySuperimposedSegments.clicked.connect(self.plotSuperimposedSegmentsWindow)
        self.pushButton_applyAutomaticShift.clicked.connect(self.shiftByOptimization)
        self.pushButton_nextCurvesAutomaticShift.clicked.connect(self.nextCurvesAutomaticShift)
        self.toolButton_exportShiftingFactors.clicked.connect(self.exportShiftingFactorsAsCSV)

        self.lineEdit_filePath_2.setText('C:/Users/Renan/OneDrive/Renan/Engenharia Civil/UMinho/10-THESIS_TEXT/06-TTSP/sub-6_2/01-EXPERIMENTAL_DATA/ARG2-summaryTTSP_TTSP_SAMPLE-NOMULTI-20250710.csv')

    #Methods that will be performed with the signals
    def exportShiftingFactorsAsCSV(self):
        #Merge shifting factor dicts into a single dict
                                                                                                   
        dummyDict = [self.seriesHorizontalShift, self.seriesVerticalShift]
        mergedShiftingFactorsDict = {}
        for k in self.seriesHorizontalShift.keys():
            mergedShiftingFactorsDict[k] = tuple(d[k] for d in dummyDict)

        #Create a QFileDialog instance
        file_dialog = QFileDialog(self)
        selected_file_path, selected_filter = file_dialog.getSaveFileName(self, "Enter name", "", "CSV file (*.CSV)")       
        with open(selected_file_path, 'w', newline='') as csvfile:
            fieldnames = ['temperature', 'horizontal shift', 'vertical shift']
            writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
            writer.writeheader()
            for key in mergedShiftingFactorsDict:
                writer.writerow({'temperature': key, 'horizontal shift': mergedShiftingFactorsDict[key][0], 'vertical shift': mergedShiftingFactorsDict[key][1]})
            # writer = csv.writer(csvfile)
            # writer.writerow(['temperature', 'horizontal shift', 'vertical shift'])
            # for key in sorted(mergedShiftingFactorsDict.keys()):
            #     writer.writerow([key] + mergedShiftingFactorsDict[key])

    def nextCurvesAutomaticShift(self):
        if self.comboBox_anchorCurve.currentIndex() < self.comboBox_anchorCurve.count()-2:
            self.comboBox_anchorCurve.setCurrentIndex(self.comboBox_anchorCurve.currentIndex()+1)
            self.comboBox_shiftingCurve.setCurrentIndex(self.comboBox_anchorCurve.currentIndex())
        
    def calculateMaxReasonableShift(self):
        """
        Calculate bounds based on fundamental physical limits, not literature bias
        """
        # Conservative physical bounds for solid materials
        Ea_min = 5000   # 5 kJ/mol - very low but physically possible
        Ea_max = 200000  # 100 kJ/mol - high but reasonable for solid materials

        R = 8.314
        # Retrieve the temperature associated with the currently selected shifting curve
        T_current = float(self.temperatureKeyword_shiftingCurve) + 273.15
        T_ref = float(25) + 273.15
        
        # Calculate bounds
        max_log_aT = (Ea_min / (2.303 * R)) * (1/T_current - 1/T_ref)
        min_log_aT = (Ea_max / (2.303 * R)) * (1/T_current - 1/T_ref)
        
        min_shift = 10**min_log_aT
        max_shift = 10**max_log_aT
        
        # Ensure positive bounds
        # min_shift_final = max(min_shift, 1e-10, self.absoluteMinimumShift if self.absoluteMinimumShift is not None else 1e-10)
        max_shift_final = min(max_shift, self.absoluteMaximumShift if self.absoluteMaximumShift is not None else 1e10)

        # max_shift = max(max_shift, min_shift * 10)

        return min_shift, max_shift_final


    def shiftByOptimization(self):
        #Perform this automatic for all pair of curves higher than the currently selected
        if self.checkBox_verticalDisplacementReferenceCurve.isChecked():
            min_shift, max_shift = self.calculateMaxReasonableShift()
            x0=[0.9999*self.seriesHorizontalShift[self.temperatureKeyword_anchorCurve]]
            x0[0] = np.clip(x0[0], min_shift, max_shift)
            bnds = [(min_shift, max_shift)]
            # bnds = [(None, min(max_shift,0.9999*self.seriesHorizontalShift[self.temperatureKeyword_shiftingCurve]))]
            # bnds = [(None, 0.9999*self.seriesHorizontalShift[self.temperatureKeyword_anchorCurve])]
            res = minimize(self.costFunction_horizontalShift, x0, args=(self.seriesVerticalShift[self.temperatureKeyword_shiftingCurve]),  method='TNC', bounds=bnds, tol=1e-8)
            self.shiftCurve(np.log10(res.x[0]),np.log10(self.seriesVerticalShift[self.temperatureKeyword_shiftingCurve]))
            logMessage = ">{0}: Optimization finished.\nHorizontal shift={1:.2f}\nStop criteria:{2}\n".format(datetime.datetime.fromisoformat( datetime.datetime.now().isoformat(timespec='seconds') ),res.x[0],res.message)
            
        else:
            min_shift, max_shift = self.calculateMaxReasonableShift()
            x0=[0.9999*self.seriesHorizontalShift[self.temperatureKeyword_anchorCurve], self.seriesVerticalShift[self.temperatureKeyword_anchorCurve]]
            x0[0] = np.clip(x0[0], min_shift, max_shift)
            #Dont allow the exactly same horizontal shift than previous temperature, as it wouldnt make physical sense, but also do not subject the optimization to much subjective in defining the 0.99
            bnds = [(min_shift,max_shift), (None, None)]

            res = minimize(self.costFunction_horizontalVerticalShift, x0,  method='TNC', bounds=bnds, tol=1e-8)
            #res = minimize(self.costFunction, x0,  method='L-BFGS-B', bounds=bnds, tol=1e-6)

            self.shiftCurve(np.log10(res.x[0]),np.log10(res.x[1]))

            # print("----------------------------")
            # print("Results of the optimization:")
            # print("Horizontal shift/vertical shift:", res.x)
            # print(res.message)
            logMessage = ">{0}: Optimization finished.\nHorizontal shift={1:.2f}\nVertifical shift={2:.2f}\nStop criteria:{3}\n".format(datetime.datetime.fromisoformat( datetime.datetime.now().isoformat(timespec='seconds') ),res.x[0],res.x[1],res.message)
        
        #Initialize self.absoluteMinimumShift or update it:
        # if self.absoluteMinimumShift is None:
        #     self.absoluteMinimumShift=res.x[0]
        # else:
        #     if self.absoluteMinimumShift < res.x[0]:
        #         self.absoluteMinimumShift=res.x[0]
        
         #Initialize self.absoluteMaximumShift or update it:
        if self.absoluteMaximumShift is None:
            self.absoluteMaximumShift=res.x[0]
        else:
            if self.absoluteMaximumShift > res.x[0]:
                self.absoluteMaximumShift=res.x[0]

        self.textBrowser_shiftingErrorsPanel.append(logMessage)

        self.superpositionErrorForManualShift()
        #Next pair of curves


    def setVerticalDisplacementPerReferenceCurve(self):
        if self.checkBox_startSuperposition.isChecked():
            self.referenceCurve=self.comboBox_referenceCurve.currentText()[:4]
            referenceTemperature=float(self.referenceCurve)+273.13 #Convert to Kelvin
            #Iterate through all data series to apply the automatic vertical shift based on T/T0
            initialWeight=1.259
            initialEvaporableWater=initialWeight*(-1.1369*25 + 92.738)/100 #This is based on the initial and final densities of the test, assuming a linear loss of water
            for temperature in self.availableTemperatures:
                currentTemperature=temperature+273.15 #Convert to Kelvin
                tempKeyword=f"{temperature:.1f}"
                #Accordingly to preliminary drying experiments at the temperature chamber
                #initialTotalEvaporableWater=0.5191932871*0.1878*1.815 #Total evaporable water at 100ºC available at beginning of test
                #waterLost=initialWeight*(1-((-2e-5)*(temperature**3)+0.0043*(temperature**2)-0.1602*temperature+1.6981)/100) 
                #self.seriesVerticalShift[tempKeyword]=currentTemperature*(initialWeight-waterLost)/(referenceTemperature*initialWeight)
                #waterLost=initialWeight*(1.5*((-2e-5)*(temperature**3)+0.0043*(temperature**2)-0.1602*temperature+1.6981)/100) 
                #self.seriesVerticalShift[tempKeyword]=1/(currentTemperature*(initialWeight-waterLost)/(referenceTemperature*initialWeight))
                # remainingEvaporableWater=initialWeight*(-1.1369*temperature + 92.738)/100 #This is based on the initial and final densities of the test, assuming a linear loss of water
                # self.seriesVerticalShift[tempKeyword]=(referenceTemperature*initialEvaporableWater)/(currentTemperature*(remainingEvaporableWater))
                # self.seriesVerticalShift[tempKeyword]=(referenceTemperature)/(currentTemperature)
                #self.seriesVerticalShift[tempKeyword]=(referenceTemperature*initialWeight)/(currentTemperature*(initialWeight-waterLost))
                #self.seriesVerticalShift[tempKeyword]=(referenceTemperature)/(currentTemperature)


                self.seriesVerticalShift[tempKeyword]=(currentTemperature/referenceTemperature)
                # self.seriesVerticalShift[tempKeyword]=1/(10**((1000/(2.303*8.314))*((1/currentTemperature)-(1/referenceTemperature))))
            #Update doubleSpinBox_shiftingFactor_verticalShift with the modified value
            temperatureKeyword_shiftingCurve=self.comboBox_shiftingCurve.currentText()[:4]
            #Now find in the shiftingTable the shifts associated to the chosen curve, and populate the appropriate spin boxes
            self.doubleSpinBox_shiftingFactor_verticalShift.setValue(np.log10(self.seriesVerticalShift[temperatureKeyword_shiftingCurve]))
            self.update_shiftingTable() 
            self.updatePlots()
        else:
            #If it was unchecked, do nothing
            pass

    def set_shiftingTable(self):
        self.shiftingFactorsTable.setRowCount(len(self.seriesHorizontalShift))
        self.update_shiftingTable()
        # self.seriesHorizontalShift.update({f"{temperature:.1f}":0})
        # self.seriesVerticalShift.update({f"{temperature:.1f}":1})
    
    def update_shiftingTable(self):
        for index, temperature in enumerate(self.seriesHorizontalShift):
            self.shiftingFactorsTable.setItem(index, 0, QTableWidgetItem(temperature))
            self.shiftingFactorsTable.setItem(index, 1, QTableWidgetItem(str("{:.3f}".format(np.log10(self.seriesHorizontalShift[temperature])))))
            self.shiftingFactorsTable.setItem(index, 2, QTableWidgetItem(str("{:.3f}".format(np.log10(self.seriesVerticalShift[temperature])))))

    def resetShiftFactors(self):
        self.seriesHorizontalShift={}
        self.seriesVerticalShift={}
        for temperature in self.availableTemperatures:
            self.seriesHorizontalShift.update({f"{temperature:.1f}":1})
            self.seriesVerticalShift.update({f"{temperature:.1f}":1})
        
        self.absoluteMinimumShift=None
        self.absoluteMaximumShift=None
        #Update plots
        self.update_shiftingTable()
        self.updatePlots()

    def applyManualShift (self):
        self.shiftCurve(self.doubleSpinBox_shiftingFactor_horizontalShift.value(),self.doubleSpinBox_shiftingFactor_verticalShift.value())
        self.superpositionErrorForManualShift()

    def shiftCurve(self,currentShiftHorizontalShift,currentShiftVerticalShift):
        #currentShiftHorizontalShift=self.doubleSpinBox_shiftingFactor_horizontalShift.value(),self.doubleSpinBox_shiftingFactor_verticalShift.value()
        #Horizontal shift
        for temperature in self.availableTemperatures:
            tempKeyword=f"{temperature:.1f}"
            #First case, if shifting curve temperature is higher than anchor curve temperature, 
            #we should displace all the curves with temperatures higher than shifting curve
            if float(self.temperatureKeyword_shiftingCurve)>float(self.temperatureKeyword_anchorCurve):
                if temperature >= float(self.temperatureKeyword_shiftingCurve):
                    self.seriesHorizontalShift[tempKeyword]=10**currentShiftHorizontalShift
            else:
            #If shifting curve temperature is lower than anchor curve temperature,
            #We should displace all curves with temperatures lower than shifting curve
                if temperature <= float(self.temperatureKeyword_shiftingCurve):
                    self.seriesHorizontalShift[tempKeyword]=10**currentShiftHorizontalShift

        #Vertical shift
        self.seriesVerticalShift[self.temperatureKeyword_shiftingCurve]=10**currentShiftVerticalShift
        self.update_shiftingTable()
       
        #Update plots
        self.updatePlots()
    
    def plotSuperimposedSegmentsWindow(self):
        
        dlg_superimposedSegment = superimposedSegmentsDlg(self.buildAndReturnSuperSegFig(),self)
        dlg_superimposedSegment.exec()

    def superpositionErrorForManualShift (self):
        #Compute measures of superimposition between anchor curve and shifting curve
        #This is only possible if fitting is available, so check it for now
        #TODO: implement this for raw points. For those we would have to devise an interpolation scheme, perhaps with exact splines
        if self.fittingFunction is not None:
            self.shiftingFrequencyRange, self.anchorFrequencyRange = self.findSuperpositionSegmentsInterval(self.seriesHorizontalShift[self.temperatureKeyword_shiftingCurve], self.seriesHorizontalShift[self.temperatureKeyword_anchorCurve])

            if self.shiftingFrequencyRange is not None:
                res = self.computeTotalCost(self.seriesVerticalShift[self.temperatureKeyword_shiftingCurve], self.seriesVerticalShift[self.temperatureKeyword_anchorCurve], 
                                            self.shiftingFrequencyRange, self.anchorFrequencyRange,
                                            self.temperatureKeyword_shiftingCurve, self.temperatureKeyword_anchorCurve)

                self.totalCost=res[0]
                self.mse_storage=res[1]
                self.mse_loss=res[2]
                self.mse_phase=res[3]
                self.storage_shiftingCurve=res[4]
                self.storage_anchorCurve=res[5]

                #Show to text browser widget
                logMessage = ">{0}: Total errors of the last attempted shift:\nStorage= {1:.2E}\nLoss=    {2:.2E}\nPhase=   {3:.2E}\nTotal=   {4:.2E}\n".format(datetime.datetime.fromisoformat( datetime.datetime.now().isoformat(timespec='seconds') ),self.mse_storage,self.mse_loss,self.mse_phase,self.totalCost)
                self.textBrowser_shiftingErrorsPanel.append(logMessage)
            else:
                logMessage = ">{0}: No superimpose section could be found for curves\n".format(datetime.datetime.fromisoformat( datetime.datetime.now().isoformat(timespec='seconds') ))
                self.textBrowser_shiftingErrorsPanel.append(logMessage)
            #Enable superseg window now that a superposition result in available
            for widget in self.widget_verifySuperimposedSegments.children(): widget.setEnabled(True)

    def costFunction_horizontalVerticalShift(self, parameters):
        '''
        parameters=[horizontal_shift_shiftingCurve, vertical_shift_shiftingCurve]
        Wrapper for cost function in the format accepted by Scipy's optimization library

        This will compute the total error between the shifting curve and all the previous curves available (and which would form part of the master curve)
        '''
        totalCost=0
        for temperature in self.availableTemperatures:
            if temperature < float(self.temperatureKeyword_shiftingCurve):
                previousCurveKeyword=f"{temperature:.1f}"
                self.shiftingFrequencyRange, self.anchorFrequencyRange = self.findSuperpositionSegmentsInterval(parameters[0], self.seriesHorizontalShift[previousCurveKeyword])

                if self.shiftingFrequencyRange is not None:
                    res = self.computeTotalCost(parameters[1], self.seriesVerticalShift[previousCurveKeyword], 
                                                self.shiftingFrequencyRange, self.anchorFrequencyRange,
                                                self.temperatureKeyword_shiftingCurve, previousCurveKeyword)

                    if self.comboBox_costFunctionType.currentText() == "Storage error":
                        cost=res[1]
                    elif self.comboBox_costFunctionType.currentText() == "Loss error":
                        cost=res[2]
                    elif self.comboBox_costFunctionType.currentText() == "Phase error":
                        cost=res[3]
                    elif self.comboBox_costFunctionType.currentText() == "Total error":
                        cost=res[0]
                    totalCost=cost+totalCost
                else:
                    totalCost=totalCost+100 #Associate an increadibly high cost to prevent algorithm from remaining here

        return totalCost

    def costFunction_horizontalShift(self, horizontalShift, verticalShift):
        '''
        parameters=[horizontal_shift_shiftingCurve, vertical_shift_shiftingCurve]
        Wrapper for cost function in the format accepted by Scipy's optimization library

        This will compute the total error between the shifting curve and all the previous curves available (and which would form part of the master curve)
        '''
        totalCost=0
        
        self.shiftingFrequencyRange, self.anchorFrequencyRange = self.findSuperpositionSegmentsInterval(horizontalShift, self.seriesHorizontalShift[self.temperatureKeyword_anchorCurve])

        if self.shiftingFrequencyRange is not None:
            res = self.computeTotalCost(verticalShift, self.seriesVerticalShift[self.temperatureKeyword_anchorCurve], 
                                        self.shiftingFrequencyRange, self.anchorFrequencyRange,
                                        self.temperatureKeyword_shiftingCurve, self.temperatureKeyword_anchorCurve)

            if self.comboBox_costFunctionType.currentText() == "Storage error":
                cost=res[1]
            elif self.comboBox_costFunctionType.currentText() == "Loss error":
                cost=res[2]
            elif self.comboBox_costFunctionType.currentText() == "Phase error":
                cost=res[3]
            elif self.comboBox_costFunctionType.currentText() == "Total error":
                cost=res[0]
            totalCost=cost+totalCost
        else:
            totalCost=totalCost+100 #Associate an increadibly high cost to prevent algorithm from remaining here
            
            #The code below is kept for legacy. It intended to use all available curves to aid in the superposition.
            #But the issue is that this created additional local minima associated to shifts that the curve was far from being superimposed to the correct curve, but was close to the other previous curves
            # if temperature < float(self.temperatureKeyword_shiftingCurve):
            #     previousCurveKeyword=f"{temperature:.1f}"
            #     self.shiftingFrequencyRange, self.anchorFrequencyRange = self.findSuperpositionSegmentsInterval(horizontalShift, self.seriesHorizontalShift[previousCurveKeyword])

            #     if self.shiftingFrequencyRange is not None:
            #         res = self.computeTotalCost(verticalShift, self.seriesVerticalShift[previousCurveKeyword], 
            #                                     self.shiftingFrequencyRange, self.anchorFrequencyRange,
            #                                     self.temperatureKeyword_shiftingCurve, previousCurveKeyword)

            #         if self.comboBox_costFunctionType.currentText() == "Storage error":
            #             cost=res[1]
            #         elif self.comboBox_costFunctionType.currentText() == "Loss error":
            #             cost=res[2]
            #         elif self.comboBox_costFunctionType.currentText() == "Phase error":
            #             cost=res[3]
            #         elif self.comboBox_costFunctionType.currentText() == "Total error":
            #             cost=res[0]
            #         totalCost=cost+totalCost
            #     else:
            #         totalCost=totalCost+100 #Associate an increadibly high cost to prevent algorithm from remaining here

        return totalCost

    def computeTotalCost(self, verticalShift_shiftingCurve, verticalShift_anchorCurve, shiftingFrequencyRange, anchorFrequencyRange, temperatureKeyword_shiftingCurve, temperatureKeyword_anchorCurve):
        #Generate the y-values associated to this frequency range
        ## Anchor curve
        storage_anchorCurve=np.log10(verticalShift_anchorCurve)+self.fittingFunction[0](anchorFrequencyRange, *self.fittingParameters[temperatureKeyword_anchorCurve][0][0])
        loss_anchorCurve=np.log10(verticalShift_anchorCurve)+self.fittingFunction[1](anchorFrequencyRange, *self.fittingParameters[temperatureKeyword_anchorCurve][1][0])
        phase_anchorCurve=np.log10(verticalShift_anchorCurve)+self.fittingFunction[2](anchorFrequencyRange, *self.fittingParameters[temperatureKeyword_anchorCurve][2][0])
        
        ## Shifting curve
        storage_shiftingCurve=np.log10(verticalShift_shiftingCurve)+self.fittingFunction[0](shiftingFrequencyRange, *self.fittingParameters[temperatureKeyword_shiftingCurve][0][0])
        loss_shiftingCurve=np.log10(verticalShift_shiftingCurve)+self.fittingFunction[1](shiftingFrequencyRange, *self.fittingParameters[temperatureKeyword_shiftingCurve][1][0])
        phase_shiftingCurve=np.log10(verticalShift_shiftingCurve)+self.fittingFunction[2](shiftingFrequencyRange, *self.fittingParameters[temperatureKeyword_shiftingCurve][2][0])
        
        #Compute the MSE associated to different curves
        frequencyRange=anchorFrequencyRange[-1]-anchorFrequencyRange[0]
        ponderingFactorOnFrequencyRange=0
        # mse_storage = np.sum(((storage_anchorCurve - storage_shiftingCurve)/np.mean([storage_anchorCurve]))**2)/(frequencyRange**ponderingFactorOnFrequencyRange)
        # mse_loss = np.sum(((loss_anchorCurve - loss_shiftingCurve)/np.mean([loss_anchorCurve]))**2)/(frequencyRange**ponderingFactorOnFrequencyRange)
        # mse_phase = np.sum(((phase_anchorCurve - phase_shiftingCurve)/np.mean([phase_anchorCurve]))**2)/(frequencyRange**ponderingFactorOnFrequencyRange)
        # mse_storage = np.sum((storage_shiftingCurve-storage_anchorCurve)**2)/(frequencyRange*len(storage_shiftingCurve))
        # mse_loss = np.sum((loss_anchorCurve-loss_shiftingCurve)**2)/(frequencyRange*len(loss_shiftingCurve))
        # mse_phase = np.sum((phase_anchorCurve-phase_shiftingCurve)**2)/(frequencyRange*len(phase_shiftingCurve))
        mse_storage = np.sum((storage_shiftingCurve-storage_anchorCurve)**2)
        mse_loss = np.sum((loss_anchorCurve-loss_shiftingCurve)**2)
        mse_phase = np.sum((phase_anchorCurve-phase_shiftingCurve)**2)
        totalCost=(((mse_storage/((0.01)**2))+(mse_loss/((0.5)**2))))**0.5 #For rheometer, taken from the relative CI width of mean storage and loss tangent measurement

        return totalCost, mse_storage, mse_loss, mse_phase, storage_shiftingCurve, storage_anchorCurve

    def findSuperpositionSegmentsInterval (self,horizontalShift_shiftingCurve, horizontalShift_anchorCurve):
        #Find the shared frequency range by the two sets of data, considering the are potentially horizontally shifted and such range may differ
        minFreqSuperSeg=np.max([np.min((self.originalFrequencies*horizontalShift_shiftingCurve)),np.min(self.originalFrequencies*horizontalShift_anchorCurve)])
        maxFreqSuperSeg=np.min([np.max((self.originalFrequencies*horizontalShift_shiftingCurve)),np.max(self.originalFrequencies*horizontalShift_anchorCurve)])
        #Identify the original frequency range that [minFreq,maxFreq] correspond for each of the curves
        #FIrst determines which curve has the largest positive horizontal shift (is dislocatted the furthest to the right)
        if maxFreqSuperSeg < minFreqSuperSeg:
            shiftingFrequencyRange=None
            anchorFrequencyRange=None
            #Then there is no overlapping betwen the curves
        else:
            if np.min(np.log10(self.originalFrequencies*horizontalShift_shiftingCurve)) <= np.min(np.log10(self.originalFrequencies*horizontalShift_anchorCurve)):
                #If this is true, the anchorCurve is more to the right than the shiftingCurve (it is the C1 curve)
                minFreqAtOriginalRange=(np.log10(minFreqSuperSeg)-np.log10(horizontalShift_anchorCurve))
                maxFreqAtOriginalRange=(np.log10(np.max(self.originalFrequencies))+np.log10(horizontalShift_shiftingCurve)-np.log10(horizontalShift_anchorCurve))
                anchorFrequencyRange=np.linspace(minFreqAtOriginalRange,maxFreqAtOriginalRange,num=100)
                #So, anchorCurve becomes the C0 curve in this case
                minFreqAtOriginalRange=(np.log10(np.min(self.originalFrequencies))+np.log10(horizontalShift_anchorCurve)-np.log10(horizontalShift_shiftingCurve))
                maxFreqAtOriginalRange=(np.log10(maxFreqSuperSeg)-np.log10(horizontalShift_shiftingCurve))
                shiftingFrequencyRange=np.linspace(minFreqAtOriginalRange,maxFreqAtOriginalRange,num=100)
            else:
                #If this is true, the anchorCurve is more to the left than the shiftingCurve (it is the C0 curve)
                minFreqAtOriginalRange=(np.log10(np.min(self.originalFrequencies))+np.log10(horizontalShift_shiftingCurve)-np.log10(horizontalShift_anchorCurve))
                maxFreqAtOriginalRange=(np.log10(maxFreqSuperSeg)-np.log10(horizontalShift_anchorCurve))
                anchorFrequencyRange=np.linspace(minFreqAtOriginalRange,maxFreqAtOriginalRange,num=100)
                #So, anchorCurve becomes the C1 curve in this case
                minFreqAtOriginalRange=(np.log10(minFreqSuperSeg)-np.log10(horizontalShift_shiftingCurve))
                maxFreqAtOriginalRange=(np.log10(np.max(self.originalFrequencies))+np.log10(horizontalShift_anchorCurve)-np.log10(horizontalShift_shiftingCurve))
                shiftingFrequencyRange=np.linspace(minFreqAtOriginalRange,maxFreqAtOriginalRange,num=100)
        return shiftingFrequencyRange, anchorFrequencyRange

    def tabChanged(self):
        self.updatePlots()

    def populate_horizontalShiftComboBox (self):
        # Clear all combo boxes before populating
        self.comboBox_referenceCurve.clear()
        self.comboBox_anchorCurve.clear()
        self.comboBox_shiftingCurve.clear()
        self.comboBox_costFunctionType.clear()
        
        self.comboBox_shiftingCurve.blockSignals(True)
        self.comboBox_anchorCurve.blockSignals(True)
        for i, temperature in enumerate(self.availableTemperatures):
            if self.temperaturesToPlot[f"{temperature:.1f}"] is True:
                self.comboBox_referenceCurve.addItem(f"{temperature:.1f}°C")
                self.comboBox_anchorCurve.addItem(f"{temperature:.1f}°C")
                self.comboBox_shiftingCurve.addItem(f"{temperature:.1f}°C")
        #Populate cost function comboBox
        self.comboBox_costFunctionType.addItem(f"Storage error")
        self.comboBox_costFunctionType.addItem(f"Loss error")
        self.comboBox_costFunctionType.addItem(f"Phase error")
        self.comboBox_costFunctionType.addItem(f"Total error")
        
        #Adjust shiftingCurve combo Box to remove the option selected in anchorCurve combo Box
        #Verify the correspondence between the text and the index
        indexToRemove=[i for i in range(self.comboBox_shiftingCurve.count()) if self.comboBox_shiftingCurve.itemText(i)==self.comboBox_anchorCurve.currentText()]
        self.comboBox_shiftingCurve.removeItem(indexToRemove[0])
        self.comboBox_shiftingCurve.blockSignals(False)
        self.comboBox_anchorCurve.blockSignals(False)
    
    def anchorCurveSelected(self, indexChanged=None):
        try:
            self.comboBox_shiftingCurve.blockSignals(True)
            self.comboBox_shiftingCurve.clear()
            for i, temperature in enumerate(self.availableTemperatures):
                if self.temperaturesToPlot[f"{temperature:.1f}"] is True:
                    self.comboBox_shiftingCurve.addItem(f"{temperature:.1f}°C")
            #Adjust shiftingCurve combo Box to remove the option selected in anchorCurve combo Box
            #Verify the correspondence between the text and the index
            indexToRemove=[i for i in range(self.comboBox_shiftingCurve.count()) if self.comboBox_shiftingCurve.itemText(i)==self.comboBox_anchorCurve.currentText()]
            self.comboBox_shiftingCurve.removeItem(indexToRemove[0])
            self.comboBox_shiftingCurve.setCurrentIndex(-1)
            self.comboBox_shiftingCurve.blockSignals(False)
            self.comboBox_shiftingCurve.setCurrentIndex(0)
            self.temperatureKeyword_anchorCurve=self.comboBox_anchorCurve.currentText()[:4]
            #Highlight shifting curves selected
            #self.highlightShiftingCurvesSelected()
        except Exception as e:
            print("Go on, this is a loophole because some actions that should be decoupled are currently coupled in the programming")

    def shiftingCurveSelected(self, indexChanged=None):
        try:
            self.temperatureKeyword_shiftingCurve=self.comboBox_shiftingCurve.currentText()[:4]
            #Now find in the shiftingTable the shifts associated to the chosen curve, and populate the appropriate spin boxes
            self.doubleSpinBox_shiftingFactor_horizontalShift.setValue(np.log10(self.seriesHorizontalShift[self.temperatureKeyword_shiftingCurve]))
            self.doubleSpinBox_shiftingFactor_verticalShift.setValue(np.log10(self.seriesVerticalShift[self.temperatureKeyword_shiftingCurve]))
            self.highlightShiftingCurvesSelected()
        except Exception as e:
            print("Go on, this is a loophole because some actions that should be decoupled are currently coupled in the programming")
    
    def highlightShiftingCurvesSelected(self):
        self.initiateColorsAndMarkers(shiftingCurveSelected=True)
        self.updatePlots()
        
    def enableHorizontalShiftControls(self):
        if self.checkBox_startSuperposition.isChecked():
            for widget in self.groupBox_horizontalShift.children():
                widget.setEnabled(True)
                if widget.objectName() == "widget_costFunctionType" or widget.objectName() == "widget_exportShiftingFactors":
                    for children in widget.children():
                        children.setEnabled(True)
            self.anchorCurveSelected()
        else:
            for widget in self.groupBox_horizontalShift.children():
                widget.setEnabled(False)
            if widget.objectName() == "widget_costFunctionType" or widget.objectName() == "widget_exportShiftingFactors":
                for children in widget.children():
                    children.setEnabled(False)
            self.checkBox_startSuperposition.setEnabled(True)
            for widget in self.widget_verifySuperimposedSegments.children(): widget.setEnabled(False)
            self.initiateColorsAndMarkers()
            self.updatePlots()

    def displayExperimentalResults(self):
        self.updatePlots()

    def handleCheckedTemperature(self, item, column):
        #Update temperaturesToPlot according to the selection of the Tree View
        if item.checkState(column) == Qt.CheckState.Checked:
            self.temperaturesToPlot[item.text(column)[:-2]]=True
            self.fittingParameters[item.text(column)[:-2]]=None #The variable was just checked again and thus fitting was not performed. So here is is reseted. Prob. not necessary, too lazy to think
            self.rawDerivativeSpline[item.text(column)[:-2]]=None #The variable was just checked again and thus fitting was not performed. So here is is reseted. Prob. not necessary, too lazy to think
        elif item.checkState(column) == Qt.CheckState.Unchecked:
            self.temperaturesToPlot[item.text(column)[:-2]]=False
            self.fittingParameters[item.text(column)[:-2]]=None
            self.rawDerivativeSpline[item.text(column)[:-2]]=None
        #Update combobox
        self.populate_horizontalShiftComboBox()
    
    def selectFittingMethod(self):
        #Activate the spinbox accordingly to the curve fitting method selected
        if self.buttonGroup_curveFittingMethod.checkedButton()==self.secondDegreePoly_curveFitting:
            self.groupBox_polynomOrder.setEnabled(True)
            self.groupBox_pronyComplex.setEnabled(False)
            self.groupBox_exponentialComponents.setEnabled(False)
            self.groupBox_cubicSpline.setEnabled(False)
        elif self.buttonGroup_curveFittingMethod.checkedButton()==self.pronyComplex_curveFitting:
            self.groupBox_polynomOrder.setEnabled(False)
            self.groupBox_pronyComplex.setEnabled(True)
            self.groupBox_exponentialComponents.setEnabled(False)
            self.groupBox_cubicSpline.setEnabled(False)
        elif self.buttonGroup_curveFittingMethod.checkedButton()==self.exponential_curveFitting:
            self.groupBox_polynomOrder.setEnabled(False)
            self.groupBox_pronyComplex.setEnabled(False)
            self.groupBox_exponentialComponents.setEnabled(True)
            self.groupBox_cubicSpline.setEnabled(False)
        elif self.buttonGroup_curveFittingMethod.checkedButton()==self.cubicSpline_curveFitting:
            self.groupBox_polynomOrder.setEnabled(False)
            self.groupBox_pronyComplex.setEnabled(False)
            self.groupBox_exponentialComponents.setEnabled(False)
            self.groupBox_cubicSpline.setEnabled(True)

    def initiateTreeWidget(self):
        self.treeWidget.blockSignals(True)
        self.treeWidget.clear()  # Clear all items before repopulating
        for temperature in self.availableTemperatures:
            parent = QTreeWidgetItem(self.treeWidget)
            parent.setText(0, f"{temperature:.1f}°C")
            parent.setCheckState(0, Qt.CheckState.Checked)
            '''
            #The code below is to allow adding childs
            for x in range(5):
                child = QTreeWidgetItem(parent)
                child.setFlags(child.flags() | Qt.ItemFlag.ItemIsUserCheckable)
                child.setText(0, "Child {}".format(x))
                child.setCheckState(0, Qt.CheckState.Unchecked)
            '''
        self.treeWidget.blockSignals(False)

    def openFilePathDialog(self):
        #Create a QFileDialog instance
        default_path = self.lineEdit_filePath_2.text() if self.lineEdit_filePath_2.text() else os.path.expanduser(r"C:\Users\Renan\OneDrive\Renan\Engenharia Civil\UMinho\10-THESIS_TEXT\06-TTSP\sub-6_2\01-EXPERIMENTAL_DATA")
        file_dialog = QFileDialog(self)
        selected_file_path,filter_selected = file_dialog.getOpenFileName(self, "Open File", default_path, 'CSV files (*.csv)')
        #Verify the user has selected an appropriate file extension
        if selected_file_path and selected_file_path.endswith("csv"):
            self.pathForFile = selected_file_path
            self.lineEdit_filePath_2.setText(selected_file_path)
            #self.comboBox_fileVisualized.clear()
            #self.comboBox_fileVisualized.addItems([selected_file_path.split('/')[-1]])
            print(self.pathForFile) if debugActivatedForDevelopment else None   
        else:
            message = ">{0}: Error opening file: please select a .{1} file.".format(datetime.datetime.now(),self.selectedFileExtension[-3:])
            self.textBrowser_log.append(message)
            self.pathForFile = None

             # Set a default directory or file path


    def readResultFile(self):
        try:
            self.checkBox_startSuperposition.setChecked(False)
            self.checkBox_startSuperposition.setEnabled(False)
            self.experimentalResults = pd.read_csv(self.lineEdit_filePath_2.text()) #This will store eventually vertically shifted values of the original experimental data
            self.experimentalResults = self.experimentalResults.assign(plot=True)
            self.availableTemperatures = None
            self.availableTemperatures = self.experimentalResults['temperature'].unique()
            self.originalFrequencies = np.sort(self.experimentalResults['frequency'].unique())
            # Ensure all (modulusType, temperature) groups have all frequencies in originalFrequencies
            # For missing frequencies, add a row with modulus=None
            all_freqs = set(self.originalFrequencies)
            # Get all unique combinations of modulusType and temperature
            unique_modulus_temp = self.experimentalResults[['modulusType', 'temperature']].drop_duplicates()
            rows_to_append = []
            for _, row in unique_modulus_temp.iterrows():
                mod_type = row['modulusType']
                temp = row['temperature']
                # Frequencies present for this group
                present_freqs = set(self.experimentalResults[
                    (self.experimentalResults['modulusType'] == mod_type) &
                    (self.experimentalResults['temperature'] == temp)
                ]['frequency'])
                missing_freqs = all_freqs - present_freqs
                for freq in missing_freqs:
                    rows_to_append.append({
                        'modulusType': mod_type,
                        'temperature': temp,
                        'frequency': freq,
                        'modulus': None,  # Use None to indicate missing value
                        'plot': False  # or True, as you wish
                    })
            if rows_to_append:
                self.experimentalResults = pd.concat(
                    [self.experimentalResults, pd.DataFrame(rows_to_append)],
                    ignore_index=True
                )
            # Remove or ignore rows with missing modulus in all downstream calculations
            # For example, before fitting or plotting, filter out rows where modulus is None or NaN
            self.initiateDictionaries()
            self.initiateTreeWidget()
            self.initiateColorsAndMarkers()
            self.initiateSplines()           
            #Plot experimental results
            self.updatePlots()
        except:
            logMessage = ">{0}: An exception occurred. This may be due to bad input. Exception description: \n {1}".format(datetime.datetime.now(),traceback.format_exc())
            print(logMessage)

    def initiateDictionaries(self):
        #Initiate the variables Which are dependent on the number of available temperatures in the analysis
        #and are dictionaries
        self.temperaturesToPlot={}
        self.fittingParameters={}
        self.rawDerivativeSpline={}
        self.seriesHorizontalShift={}
        self.seriesVerticalShift={}
        for temperature in self.availableTemperatures:
            self.temperaturesToPlot.update({f"{temperature:.1f}":True})
            self.fittingParameters.update({f"{temperature:.1f}":None})
            self.rawDerivativeSpline.update({f"{temperature:.1f}":None})
            self.seriesHorizontalShift.update({f"{temperature:.1f}":1})
            self.seriesVerticalShift.update({f"{temperature:.1f}":1})
        #Update combobox
        self.populate_horizontalShiftComboBox()
        #Update shifting factors table widget
        self.set_shiftingTable()

    def initiateColorsAndMarkers(self, shiftingCurveSelected=False):
        if shiftingCurveSelected is False:
            #Define colors and markers that will be available to consistently index the same temperature series during runtime
            N=len(self.availableTemperatures) #Number of different data series
            totalMarkers=['o', 's', '*', 'v', '^', 'D', 'h', 'x', '+', '8', 'p', '<', '>', 'd', 'H','o', 's', '*', 'v', '^', 'D', 'h', 'x', '+', '8', 'p', '<', '>', 'd', 'H']
            #colors = plt.cm.viridis(np.linspace(0,1,len(self.availableTemperatures)))
            self.availableColors=plt.cm.viridis(np.linspace(0,1,N))
            self.availableMarkers=totalMarkers[:N]
        else:
            #Define colors and markers that will be available to consistently index the same temperature series during runtime
            N=len(self.availableTemperatures) #Number of different data series
            totalMarkers=['o', 's', '*', 'v', '^', 'D', 'h', 'x', '+', '8', 'p', '<', '>', 'd', 'H','o', 's', '*', 'v', '^', 'D', 'h', 'x', '+', '8', 'p', '<', '>', 'd', 'H']
            #colors = plt.cm.viridis(np.linspace(0,1,len(self.availableTemperatures)))
            #Reference temperature
            indexAnchorCurve=[i for i, temp in enumerate(self.availableTemperatures) if float(self.comboBox_anchorCurve.currentText()[:4])==temp]
            indexShiftingCurve=[i for i, temp in enumerate(self.availableTemperatures) if float(self.comboBox_shiftingCurve.currentText()[:4])==temp]
            self.availableColors=plt.cm.gist_gray(np.linspace(0.45,0.75,N))
            self.availableColors[indexAnchorCurve[0]]=[1,0,0,1]
            self.availableColors[indexShiftingCurve[0]]=[0,0,1,1]
            self.availableMarkers=totalMarkers[:N]

    def initiateSplines(self):
        '''
        Compute splines and their derivatives directly from experimental results, by using a 1D spline smoothing function
        '''
        for i, temperature in enumerate(self.availableTemperatures):
            if self.temperaturesToPlot[f"{temperature:.1f}"] is True:
                ##Storage modulus
                selectedIndex=self.experimentalResults[(self.experimentalResults['temperature']== temperature) & (self.experimentalResults['modulusType']=="storage")].index
                selectedModulus = self.experimentalResults.iloc[selectedIndex]['modulus']
                spline_storage = UnivariateSpline(self.originalFrequencies, selectedModulus/1e9, s=0)
                selectedIndex=self.experimentalResults[(self.experimentalResults['temperature']== temperature) & (self.experimentalResults['modulusType']=="loss")].index
                selectedModulus = self.experimentalResults.iloc[selectedIndex]['modulus']
                spline_loss = UnivariateSpline(self.originalFrequencies, selectedModulus, s=0)
                self.rawDerivativeSpline[f"{temperature:.1f}"]=[spline_storage.derivative(),spline_loss.derivative()]
    
    def filter_data_for_curve_fitting(self,xdata, ydata):
        """Curve fitting that automatically handles NaN values"""
        # Create mask for valid (non-NaN) data
        valid_mask = ~(np.isnan(xdata) | np.isnan(ydata))
        
        if valid_mask.sum() < 2:  # Need at least 2 points to fit
            raise ValueError("Not enough valid data points for curve fitting")
        
        # Fit only on valid data
        return xdata[valid_mask], ydata[valid_mask]
        
    #Definition of methods to perform with the signals
    ##Run analysis
    def curveFitting(self):
        '''
        This method performs the curve fitting chosen and populate the properties that will contain associated functions to the curve fitting
        The TTSP is made based on graphs of log10(aw) vs. log10(bE*), but curve fitting functions will be defined as simple functions of y=f(x) of the several types
        We will know they are being fitted to a log10(aw) vs. log10(bE*) because the fitting data passed to the fitting procedures will be x=log10(w) and y=log10(E*) (E*=E' or E'')/
        So, curves are fitted to the unshifted data curves at log10(aw) and log10(bE*).
        '''
        self.resetShiftFactors()
        if 	self.secondDegreePoly_curveFitting.isChecked():
            #If true, we should fit a 2nd degree polynom to the data
            fittingOrder=self.spinBox_polynomOrder.value()
            initialGuesses = [1 for term in np.arange(0, fittingOrder)]  # Replace with value (an array)
            parametersList = [0 for term in np.arange(0, fittingOrder)]
            #Define curve to be fitted
            def func(x, *parametersList):
                #Unroll parameters list
                f=0
                for index,term in enumerate(parametersList):
                    #Build a polynom of the general form c0*(log10(x)**0)+c1*(log10(x)**1)+c2*(log10(x)**2)+...+cn*(log10(x)**n)
                    f = f + term*x**index
                return f
            self.fittingFunction=[func, func, func]

            #Define derivative curve from fitting
            def derivate_func(x, *parametersList):
                #Unroll parameters list
                f=0
                for index,term in enumerate(parametersList):
                    if index == 0:
                        #The constant term becomes zero
                        pass
                    else: 
                        #Build the derivative of a polynom of the general form c0*(log10(x)**0)+c1*(log10(x)**1)+c2*(log10(x)**2)+...+cn*(log10(x)**n)
                        f = f + term*index*x**(index-1)
                return f
            self.fittingDerivativeFunction=[derivate_func, derivate_func]
        elif self.exponential_curveFitting.isChecked():
            fittingOrder=self.spinBox_exponentialComponents.value()
            initialGuesses = [1 for term in np.arange(0, 2*fittingOrder+1)]  # Replace with value (an array)
            parametersList = [0 for term in np.arange(0, 2*fittingOrder+1)]
            #Define curve to be fitted
            def func(x, *parametersList):
                #Unroll parameters list
                f=parametersList[0]
                index = 1
                for term in np.arange(0,(len(parametersList)-1)/2):
                    #Build a exponential series of the general form α*(exp(β*x))
                    α=parametersList[index]
                    β=parametersList[index+1]
                    f = f + α*(1-np.exp(-x/β))
                    index=index+2
                return f      
            self.fittingFunction=[func, func, func]

            #Define derivative curve from fitting
            def derivate_func(x, *parametersList):
                #Unroll parameters list
                f=0 #The constant term becomes zero
                index = 1
                for term in np.arange(0,(len(parametersList)-1)/2):
                    #Build a exponential series of the general form α*(exp(β*x))
                    α=parametersList[index]
                    β=parametersList[index+1]
                    f = f + (α/β)*(np.exp(-x/β))
                    index=index+2
                return f 
            self.fittingDerivativeFunction=[derivate_func, derivate_func]
        elif self.pronyComplex_curveFitting.isChecked():
            #This one is after 10.1016/S0020-7683(98)00055-9
            fittingOrder=self.spinBox_pronyComplex.value()
            initialGuesses = [1 for term in np.arange(0, 2*fittingOrder+1)]  # Replace with value (an array)
            parametersList = [0 for term in np.arange(0, 2*fittingOrder+1)]
            #Define curve to be fitted
            def func_storage(x, *parametersList):
                #This will be for storage modulus (eq. 16 of doi above)
                #As there the variable is defined as angular frequency (ω=2πf)
                #Here we will leave the input variable x to be frequency f, in Hz, but will transform to angular frequency
                #Maybe this can help improve optimization (although change in this would just reflect in other fitting parameters)
                #Unroll parameters list
                index = 1
                f=parametersList[0] #This will be a constant term, helps in fitting
                for term in np.arange(0,(len(parametersList)-1)/2):
                    #Build a series of the general form [(x**2)*(ρ_n**2)*(E_n)]/[(x**2)*(ρ_n**2)+1]
                    ρ=parametersList[index]
                    E=parametersList[index+1]
                    f = f + (((x)**2)*(ρ**2)*E)/(((x)**2)*(ρ**2)+1)
                    index=index+2
                return f    
            def func_loss(x, *parametersList):
                #This will be for loss tangent (eq. 17 of doi above)
                #As there the variable is defined as angular frequency (ω=2πf)
                #Here we will leave the input variable x to be frequency f, in Hz, but will transform to angular frequency
                #Maybe this can help improve optimization (although change in this would just reflect in other fitting parameters)
                #Unroll parameters list
                index = 1
                f=parametersList[0] #This will be a constant term, helps in fitting
                for term in np.arange(0,(len(parametersList)-1)/2):
                    #Build a series of the general form [(x**2)*(ρ_n**2)*(E_n)]/[(x**2)*(ρ_n**2)+1]
                    ρ=parametersList[index]
                    E=parametersList[index+1]
                    f = f + (((x))*(ρ)*E)/(((x)**2)*(ρ**2)+1)
                    index=index+2
                return f        
            self.fittingFunction=[func_storage, func_loss, func_loss]

            #Define derivative curve from fitting
            def derivate_func_storage(x, *parametersList):
                #Unroll parameters list
                f=0 #The constant term becomes zero
                index = 1
                for term in np.arange(0,(len(parametersList)-1)/2):
                    ρ=parametersList[index]
                    E=parametersList[index+1]
                    f = f + 2*E*((ρ**2)*(x))/((((x)**2)*(ρ**2)+1)**2)
                    index=index+2
                return f        

            def derivate_func_loss(x, *parametersList):
                #Unroll parameters list
                f=0 #The constant term becomes zero
                index = 1
                for term in np.arange(0,(len(parametersList)-1)/2):
                    ρ=parametersList[index]
                    E=parametersList[index+1]
                    f = f + E*(ρ-(ρ**3)*(x**2))/((((x)**2)*(ρ**2)+1)**2)
                    index=index+2
                return f        
            self.fittingDerivativeFunction=[derivate_func_storage, derivate_func_loss]
        elif self.cubicSpline_curveFitting.isChecked():
            def func(x, *splineFunction):
                #This is a mock-up function just to make the spline framework of SciPy compatible with the logic of the other curves
                return splineFunction[0](x)
            self.fittingFunction=[func, func, func]
            
            #Define derivative curve from fitting
            def func_derivative(x, *splineFunction):
                #This is a mock-up function just to make the spline framework of SciPy compatible with the logic of the other curves
                return splineFunction[0].derivative()(x)
            self.fittingDerivativeFunction=[func_derivative, func_derivative]
        
        
        #Make the fitting
        for i, temperature in enumerate(self.availableTemperatures):
            if self.temperaturesToPlot[f"{temperature:.1f}"] is True:
                if self.cubicSpline_curveFitting.isChecked():
                    #Spline fitting is made through a different framework in SciPy
                    ##Storage modulus
                    selectedIndex=self.experimentalResults[(self.experimentalResults['temperature']== temperature) & (self.experimentalResults['modulusType']=="storage")].index
                    selectedStorageModulus = self.experimentalResults.iloc[selectedIndex]['modulus']
                    x= np.log10(self.originalFrequencies)
                    y= np.log10(selectedStorageModulus/1e9)
                    x_filtered, y_filtered = self.filter_data_for_curve_fitting(x,y)
                    spline_storage=make_interp_spline(x_filtered, y_filtered, k=int(self.spinBox_order_cubicSpline.value()), t=None, bc_type=None, axis=0, check_finite=True)
                    #spline_storage = UnivariateSpline(np.log10(self.originalFrequencies), np.log10(selectedStorageModulus/1e9), s=self.spinBox_smooth_cubicSpline.value(),k=self.spinBox_order_cubicSpline.value())
                    
                    selectedIndex=self.experimentalResults[(self.experimentalResults['temperature']== temperature) & (self.experimentalResults['modulusType']=="loss")].index
                    selectedLossModulus = self.experimentalResults.iloc[selectedIndex]['modulus']
                    
                    lossModulus=np.array([y*x for x,y in zip(selectedStorageModulus,selectedLossModulus)])
                    y1=np.log10(lossModulus/1e9)
                    x_filtered1, y_filtered1 = self.filter_data_for_curve_fitting(x,y1)
                    spline_loss=make_interp_spline(x_filtered1, y_filtered1, k=int(self.spinBox_order_cubicSpline.value()), t=None, bc_type=None, axis=0, check_finite=True)
                    #spline_loss = UnivariateSpline(np.log10(self.originalFrequencies), np.log10(selectedLossModulus/1e9), s=self.spinBox_smooth_cubicSpline.value(),k=self.spinBox_order_cubicSpline.value())
                    
                    y2=np.log10(selectedLossModulus)
                    x_filtered2, y_filtered2 = self.filter_data_for_curve_fitting(x,y2)
                    spline_phase=make_interp_spline(x_filtered2, y_filtered2, k=int(self.spinBox_order_cubicSpline.value()), t=None, bc_type=None, axis=0, check_finite=True)
                    #spline_phase = UnivariateSpline(np.log10(self.originalFrequencies), np.log10(tangentPhaseAngle), s=self.spinBox_smooth_cubicSpline.value(),k=self.spinBox_order_cubicSpline.value())
                    self.fittingParameters[f"{temperature:.1f}"]=[[[spline_storage], None],[[spline_loss], None],[[spline_phase], None]]

                else:
                    #This temperature is selected so we should perform curve-fitting to it
                    #Perform fitting of storage modulus
                    selectedIndex=self.experimentalResults[(self.experimentalResults['temperature']== temperature) & (self.experimentalResults['modulusType']=="storage")].index
                    selectedStorageModulus = self.experimentalResults.iloc[selectedIndex]['modulus']
                    x= np.log10(self.originalFrequencies)
                    y= np.log10(selectedStorageModulus/1e9)
                    x_filtered, y_filtered = self.filter_data_for_curve_fitting(x,y)
                    popt_storage, pcov_storage = curve_fit(self.fittingFunction[0],  x_filtered, y_filtered, p0=[initialGuesses], maxfev=6000000)

                    selectedIndex=self.experimentalResults[(self.experimentalResults['temperature']== temperature) & (self.experimentalResults['modulusType']=="loss")].index
                    selectedLossModulus = self.experimentalResults.iloc[selectedIndex]['modulus']

                    #Perform fitting of loss modulus
                    lossModulus=np.array([y*x for x,y in zip(selectedStorageModulus,selectedLossModulus)])
                    y1=np.log10(lossModulus/1e9)
                    x_filtered1, y_filtered1 = self.filter_data_for_curve_fitting(x,y1)
                    popt_loss, pcov_loss = curve_fit(self.fittingFunction[1], x_filtered1, y_filtered1, p0=[initialGuesses], maxfev=6000000)

                    y2=np.log10(selectedLossModulus)
                    x_filtered2, y_filtered2 = self.filter_data_for_curve_fitting(x,y2)
                    popt_phase, pcov_phase = curve_fit(self.fittingFunction[1], x_filtered2, y_filtered2, p0=[initialGuesses], maxfev=6000000)
                    self.fittingParameters[f"{temperature:.1f}"]=[[popt_storage, pcov_storage],[popt_loss, pcov_loss],[popt_phase, pcov_phase]]

    
        #Plot fitting results
        self.updatePlots()
        self.checkBox_startSuperposition.setEnabled(True)

    def runAnalysis(self):
        worker = Worker(self)
        worker.signals.updateGraph.connect(self.printGraphToCanvas)
        worker.signals.updateProgressBar.connect(self.updateProgressBar)
        worker.signals.updateLogMessage.connect(self.updateLogMessage)
        # Execute
        self.threadpool.start(worker)

    ##Plot-related methods
    def buildAndReturnSuperSegFig(self):
                
        self.fig_superSeg = Figure()
        self.ax_superSeg_right = self.fig_superSeg.add_subplot(111)
        self.ax_superSeg_right.set_ylabel("$log_{10}(E'\\cdot\\beta_{t})$")
        self.ax_superSeg_right.set_xlabel("$log_{10}(\\omega\\cdot\\alpha_{t})$")
        self.ax_superSeg_right.grid(which='both', axis='both', linestyle='-', color='whitesmoke') 
        self.ax_superSeg_right.set_axisbelow(True)
        
        #SUperimposed segments
        self.ax_superSeg_right.plot(self.shiftingFrequencyRange+np.log10(self.seriesHorizontalShift[self.temperatureKeyword_shiftingCurve]),self.storage_shiftingCurve,"gray",linestyle="-",linewidth=10, label="superimposed\nsegment")
        self.ax_superSeg_right.plot(self.anchorFrequencyRange+np.log10(self.seriesHorizontalShift[self.temperatureKeyword_anchorCurve]),self.storage_anchorCurve,"gray",linestyle="-",linewidth=10,label=None)

        #Whole curves
        shiftingCurveFrequencies=np.log10(self.originalFrequencies*self.seriesHorizontalShift[self.temperatureKeyword_shiftingCurve])
        shiftingCurveModulus=np.log10(self.seriesVerticalShift[self.temperatureKeyword_shiftingCurve])+self.fittingFunction[0](np.log10(self.originalFrequencies), *self.fittingParameters[self.temperatureKeyword_shiftingCurve][0][0])
        self.ax_superSeg_right.plot(shiftingCurveFrequencies,shiftingCurveModulus,"C0",linestyle="-",label="Shifting")
        anchorCurveFrequencies=np.log10(self.originalFrequencies*self.seriesHorizontalShift[self.temperatureKeyword_anchorCurve])
        anchorCurveModulus=np.log10(self.seriesVerticalShift[self.temperatureKeyword_anchorCurve])+self.fittingFunction[0](np.log10(self.originalFrequencies), *self.fittingParameters[self.temperatureKeyword_anchorCurve][0][0])
        self.ax_superSeg_right.plot(anchorCurveFrequencies,anchorCurveModulus,"C1",linestyle="-",label="Anchor")

        '''
        #FInd minfreq and maxfreq
        self.ax_superSeg_right.axvline(np.log10(self.minFreqSuperSeg),-1,1,linestyle="-",color="b")
        self.ax_superSeg_right.axvline(np.log10(self.maxFreqSuperSeg),-1,1,linestyle="-",color="b")


        #f'_minfreq for C0 curve
        XminShift=np.min(self.shiftingFrequencyRange)
        XmaxShift=np.max(self.shiftingFrequencyRange)
        YminSHift=self.seriesVerticalShift[self.temperatureKeyword_shiftingCurve]*self.fittingFunction[0](XminShift, *self.fittingParameters[self.temperatureKeyword_shiftingCurve][0][0])
        YmaxSHift=self.seriesVerticalShift[self.temperatureKeyword_shiftingCurve]*self.fittingFunction[0](XmaxShift, *self.fittingParameters[self.temperatureKeyword_shiftingCurve][0][0])
        self.ax_superSeg_right.scatter([XminShift,XmaxShift],[YminSHift,YmaxSHift],s=50,marker="x",color="b", label=None)
        '''
        self.ax_superSeg_right.legend(ncol=3)
        self.fig_superSeg.set_tight_layout(True)

        return self.fig_superSeg

    def updatePlots(self):
        '''
        This method allows updating the plots. It is only here that Figure objects are assembled and sent to be plotted on methods of update Graph (i.e., self.printGraphToCanvas)
        So any changes to plots should be made here.
        This includes shifting. They are only applied to the data here, prior to plotting.
        It only updates all of the graphs at once. This is costly but the app is not intended for lots of changes to be made, or for very fast response now.
        '''
        #Only deal with figures of the current visualized tab, to speed up processing
        selectedTabIndex=self.tabWidget.currentIndex()
        #Clear figures for modulus
        
        for f,s in [(f,s) for f in ['storage','loss'] for s in ['raw','derivative']]:
            self.clearFigure(f,s)
        #Clear figure for phase angle and shifts
        self.clearFigure('lossModulus','raw')
        self.clearFigure('horizontalShift')
        self.clearFigure('verticalShift')

        try:
            #Plot experimental results
            for i, temperature in enumerate(self.availableTemperatures):
                temperatureKeyword=f"{temperature:.1f}"
                if self.temperaturesToPlot[temperatureKeyword] is True:
                    #Filter appropriate results
                    ##Storage modulus
                    selectedIndex=self.experimentalResults[(self.experimentalResults['temperature']== temperature) & (self.experimentalResults['modulusType']=="storage")].index
                    selectedStorageModulus = self.experimentalResults.iloc[selectedIndex]['modulus']
                    #Get x variables that will be transverse to all plots
                    x=np.log10(self.seriesHorizontalShift[temperatureKeyword]*self.originalFrequencies)
                    #Raw
                    if self.checkBox_showExperimentalPoints.isChecked(): 
                        ###Experimental raw
                        y=np.log10(self.seriesVerticalShift[temperatureKeyword]*selectedStorageModulus/1e9)
                        self.buildFigure(x, y,temperature, 'storage','raw', color=self.availableColors[i], marker=self.availableMarkers[i])     
                        ###Experimental spline
                        y=np.log10(self.seriesVerticalShift[temperatureKeyword])+self.rawDerivativeSpline[temperatureKeyword][0](np.log10(self.originalFrequencies))
                        self.buildFigure(x, y,temperature, 'storage', 'derivative', color=self.availableColors[i], marker=self.availableMarkers[i], type="experimental")
                    #Fitting
                    if self.fittingParameters[temperatureKeyword] is not None: #Just to verify if fitting has already been done
                        ###Fitting raw
                        y=np.log10(self.seriesVerticalShift[temperatureKeyword])+self.fittingFunction[0](np.log10(self.originalFrequencies), *self.fittingParameters[temperatureKeyword][0][0])
                        self.buildFigure(x, y,temperature, 'storage', 'raw', color=self.availableColors[i], type="fitting")
                        y=np.log10(self.seriesVerticalShift[temperatureKeyword])+self.fittingDerivativeFunction[0](np.log10(self.originalFrequencies), *self.fittingParameters[temperatureKeyword][0][0])
                        self.buildFigure(x, y,temperature, 'storage', 'derivative', color=self.availableColors[i], type="fitting")
                    
                    ##Loss tangent
                    selectedIndex=self.experimentalResults[(self.experimentalResults['temperature']== temperature) & (self.experimentalResults['modulusType']=="loss")].index
                    selectedLossTangent = self.experimentalResults.iloc[selectedIndex]['modulus']
                    #Raw
                    if self.checkBox_showExperimentalPoints.isChecked():
                        ###Experimental raw 
                        y=np.log10(self.seriesVerticalShift[temperatureKeyword]*selectedLossTangent)
                        self.buildFigure(x, y,temperature,'loss','raw', color=self.availableColors[i], marker=self.availableMarkers[i])
                        ###Experimental spline
                        y=np.log10(self.seriesVerticalShift[temperatureKeyword])+self.rawDerivativeSpline[temperatureKeyword][1](np.log10(self.originalFrequencies))
                        self.buildFigure(x, y,temperature, 'loss', 'derivative', color=self.availableColors[i], marker=self.availableMarkers[i], type="experimental")
                    #Fitting
                    if self.fittingParameters[temperatureKeyword] is not None: #Just to verify if fitting has already been done
                        ###Fitting raw
                        y=np.log10(self.seriesVerticalShift[temperatureKeyword])+self.fittingFunction[2](np.log10(self.originalFrequencies), *self.fittingParameters[temperatureKeyword][2][0])
                        self.buildFigure(x, y,temperature, 'loss', 'raw', color=self.availableColors[i], type="fitting")    
                        y=np.log10(self.seriesVerticalShift[temperatureKeyword])+self.fittingDerivativeFunction[1](np.log10(self.originalFrequencies), *self.fittingParameters[temperatureKeyword][1][0])
                        self.buildFigure(x, y,temperature, 'loss', 'derivative', color=self.availableColors[i], type="fitting")    
                    
                    ##Loss Modulus
                    #Raw
                    tangentPhaseAngle=np.array([y*x/(1e9) for x,y in zip(selectedStorageModulus,selectedLossTangent)])
                    if self.checkBox_showExperimentalPoints.isChecked():
                        ###Experimental raw
                        y=np.log10(self.seriesVerticalShift[temperatureKeyword]*tangentPhaseAngle)
                        self.buildFigure(x, y,temperature,'lossModulus','raw', color=self.availableColors[i], marker=self.availableMarkers[i])
                    #Fitting
                    if self.fittingParameters[temperatureKeyword] is not None: #Just to verify if fitting has already been done
                        ###Fitting raw
                        y=np.log10(self.seriesVerticalShift[temperatureKeyword])+self.fittingFunction[1](np.log10(self.originalFrequencies), *self.fittingParameters[temperatureKeyword][1][0])
                        self.buildFigure(x, y,temperature, 'lossModulus', 'raw', color=self.availableColors[i], type="fitting")    

            ##Shifts
            #Raw
            if self.checkBox_startSuperposition.isChecked(): #Just to verify if shifting was enabled
                ###horizontal shift
                x=[key for key in self.seriesHorizontalShift]
                y=[np.log10(self.seriesHorizontalShift[key]) for key in self.seriesHorizontalShift]
                self.buildFigure(x, y,temperature, 'horizontalShift', 'fitting', color=self.availableColors[i], type="fitting")  
                x=[key for key in self.seriesVerticalShift]
                y=[np.log10(self.seriesVerticalShift[key]) for key in self.seriesVerticalShift]
                self.buildFigure(x, y,temperature, 'verticalShift', 'fitting', color=self.availableColors[i], type="fitting")    
                        
            self.printGraphToCanvas(plotToUpdate=0)
            self.printGraphToCanvas(plotToUpdate=1)
            self.printGraphToCanvas(plotToUpdate=2)
            self.printGraphToCanvas(plotToUpdate=3)
            self.printGraphToCanvas(plotToUpdate=4)
            self.printGraphToCanvas(plotToUpdate=5)
        except:
            logMessage = ">{0}: An exception occurred. This may be due to bad input. Exception description: \n {1}".format(datetime.datetime.now(),traceback.format_exc())
            print(logMessage)

    def buildFigure(self, frequency, modulus, temperature, dataSeries, plotType, color, type="experimental", marker=None):
        #Chose appropriate axes:
        if dataSeries=="storage" and plotType=="raw":
            workingAxes=self.ax_rawStorage
            workingFig=self.fig_rawStorage
        elif dataSeries=="storage" and plotType=="derivative":
            workingAxes=self.ax_derivativeStorage
            workingFig=self.fig_derivativeStorage
        elif dataSeries=="loss" and plotType=="raw":
            workingAxes=self.ax_rawLossTangent
            workingFig=self.fig_rawLossTangent
        elif dataSeries=="loss" and plotType=="derivative":
            workingAxes=self.ax_derivativeLossTangent
            workingFig=self.fig_derivativeLossTangent
        elif dataSeries=="lossModulus":
            workingAxes=self.ax_lossModulus
            workingFig=self.fig_lossModulus
        elif dataSeries=="horizontalShift":
            workingAxes=self.ax_horizontalShift
            workingFig=self.fig_horizontalShift
        elif dataSeries=="verticalShift":
            workingAxes=self.ax_verticalShift
            workingFig=self.fig_verticalShift
        else:
            logMessage = ">{0}: An exception occurred. Plot attempted is not defined in the code. Review ploting definitions provided.".format(datetime.datetime.now())
            print(logMessage)

        #Type will define whether it is experimental results to be plotted as scatter plots
        #or if the are fitting results, to be plotted as lines
        if type == "experimental": 
            workingAxes.scatter(frequency, modulus, label=f"{temperature:.1f}°C",color=color,marker=marker)
            workingAxes.legend(ncol=3)
        elif type == "fitting": 
            if dataSeries=="horizontalShift" or dataSeries=="verticalShift":
                workingAxes.plot(frequency, modulus, label=None,color="C0")
                workingAxes.scatter(frequency, modulus, label=None,color="C0")
            elif self.checkBox_showExperimentalPoints.isChecked(): 
                workingAxes.plot(frequency, modulus, label=None,color=color)
                workingAxes.legend(ncol=3)
            else:
                workingAxes.plot(frequency, modulus, label=f"{temperature:.1f}°C",color=color)
                workingAxes.legend(ncol=3)
        workingFig.set_tight_layout(True)

    def clearFigure(self, dataSeries, plotType="raw"):
        #Chose appropriate axes:
        if dataSeries=="storage" and plotType=="raw":
            self.fig_rawStorage = Figure()
            self.ax_rawStorage = self.fig_rawStorage.add_subplot(111)
            workingAxes=self.ax_rawStorage
        elif dataSeries=="storage" and plotType=="derivative":
            self.fig_derivativeStorage = Figure()
            self.ax_derivativeStorage = self.fig_derivativeStorage.add_subplot(111)
            workingAxes=self.ax_derivativeStorage
        elif dataSeries=="loss" and plotType=="raw":
            self.fig_rawLossTangent = Figure()
            self.ax_rawLossTangent = self.fig_rawLossTangent.add_subplot(111)
            workingAxes=self.ax_rawLossTangent
        elif dataSeries=="loss" and plotType=="derivative":
            self.fig_derivativeLossTangent = Figure()
            self.ax_derivativeLossTangent = self.fig_derivativeLossTangent.add_subplot(111)
            workingAxes=self.ax_derivativeLossTangent
        elif dataSeries=="lossModulus" and plotType=="raw":
            self.fig_lossModulus = Figure()
            self.ax_lossModulus = self.fig_lossModulus.add_subplot(111)
            workingAxes=self.ax_lossModulus
        elif dataSeries=="horizontalShift" and plotType=="raw":
            self.fig_horizontalShift = Figure()
            self.ax_horizontalShift = self.fig_horizontalShift.add_subplot(111)
            workingAxes=self.ax_horizontalShift
        elif dataSeries=="verticalShift" and plotType=="raw":
            self.fig_verticalShift = Figure()
            self.ax_verticalShift = self.fig_verticalShift.add_subplot(111)
            workingAxes=self.ax_verticalShift
        else:
            logMessage = ">{0}: An exception occurred. Plot attempted is not defined in the code. Review ploting definitions provided.".format(datetime.datetime.now())
            print(logMessage)

        if plotType == "raw":
            if dataSeries=="lossModulus":
                workingAxes.set_ylabel("$log_{10}(E''\\cdot\\beta_{t})$")
            elif dataSeries=="storage":
                workingAxes.set_ylabel("$log_{10}(E'\\cdot\\beta_{t})$")
            elif dataSeries=="loss":
                workingAxes.set_ylabel("$log_{10}(\\tan(\\delta)\\cdot\\beta_{t})$")
            elif dataSeries=="horizontalShift":
                workingAxes.set_ylabel("$log_{10}(\\alpha_{t})$")
            elif dataSeries=="verticalShift":
                workingAxes.set_ylabel("$log_{10}(\\beta_{t})$")
        elif plotType == "derivative":
            workingAxes.set_ylabel(f"Derivative of $log_{{{10}}}$ of {dataSeries} modulus frequency spectrum")
        else: 
            logMessage = ">{0}: An exception occurred. Plot attempted is not defined in the code. Review ploting definitions provided.".format(datetime.datetime.now())
            print(logMessage)

        if dataSeries=="horizontalShift" or dataSeries=="verticalShift":
            workingAxes.set_xlabel('Temperature (°C)')
        else:
            workingAxes.set_xlabel('$log_{10}(\\omega\\cdot\\alpha_{t})$')
        #workingAxes.set_xscale('log')
        #workingAxes.set_yscale('log')
        #plt.xlim([1e-2,22])
        #self.ax_rawStorage.set_ylim((-0.2, None))
        workingAxes.grid(which='both', axis='both', linestyle='-', color='whitesmoke') 
        workingAxes.set_axisbelow(True)

    def printGraphToCanvas(self, plotToUpdate=None):
        #plotToUupdate is an int that index which graph should be updated
        if plotToUpdate is not None:
            try:
                selectedTabIndex=self.tabWidget.currentIndex()
                if plotToUpdate == 0: 
                    if selectedTabIndex==0: self.graph_rawStorage.update_figure(self.fig_rawStorage)
                    if selectedTabIndex==1: self.graph_rawStorage_2.update_figure(self.fig_rawStorage)
                elif plotToUpdate == 1: 
                    if selectedTabIndex==0: self.graph_rawLoss.update_figure(self.fig_rawLossTangent)
                    if selectedTabIndex==1: self.graph_rawLoss_2.update_figure(self.fig_rawLossTangent)
                elif plotToUpdate == 2: 
                    if selectedTabIndex==0: self.graph_derivativeStorage.update_figure(self.fig_derivativeStorage)
                    if selectedTabIndex==2: self.graph_derivativeStorage_2.update_figure(self.fig_derivativeStorage)
                elif plotToUpdate == 3: 
                    if selectedTabIndex==0: self.graph_derivativeLoss.update_figure(self.fig_derivativeLossTangent)
                    if selectedTabIndex==2: self.graph_derivativeLoss_2.update_figure(self.fig_derivativeLossTangent)
                elif plotToUpdate == 4: 
                    if selectedTabIndex==3: self.graph_phaseAngle.update_figure(self.fig_lossModulus)
                elif plotToUpdate == 5: 
                    if selectedTabIndex==4: 
                        self.graph_horizontalShift.update_figure(self.fig_horizontalShift)
                        self.graph_verticalShift.update_figure(self.fig_verticalShift)
            except Exception as e:
                logMessage = ">{0}: An exception occurred. This may be due to bad input. Exception description: \n {1}".format(datetime.datetime.now(),traceback.format_exc())
                print(logMessage)
    ##Complementary functions

    def updateLogMessage(self, message):
        self.textBrowser_log.append(message)
    
    def try_float(self,v):
        #Convert a string to float and handle the case the string is empty, converting it to None
        try:
            return float(v)
        except Exception:
            return None

class superimposedSegmentsDlg(QDialog):
    def __init__(self, figToPlot, parent=None):
        super().__init__(parent)
        #Load the dialog's GUI
        uic.loadUi(os.path.join(basedir,'UI/showSuperimposedSegmentsDlg.ui'), self)
        self.graph_superimposedSegments.update_figure(figToPlot)
        #Now apply shift

class aboutDlg(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        #Load the dialog's GUI
        uic.loadUi(os.path.join(basedir,'UI/aboutDialog.ui'), self)

class WorkerSignals(QObject):
    updateGraph = pyqtSignal(int)
    updateProgressBar = pyqtSignal(list)
    updateLogMessage = pyqtSignal(str)

class Worker(QRunnable):
    '''
    Worker thread

    Inherits from QRunnable to handler worker thread setup, signals and wrap-up.

    :param callback: The function callback to run on this worker thread. Supplied args and
                     kwargs will be passed through to the runner.
    :type callback: function
    :param args: Arguments to pass to the callback function
    :param kwargs: Keywords to pass to the callback function
    '''

    def __init__(self, analysisObject):
        super(Worker, self).__init__()
        '''
        updatePlotInBatchAnalysis: bool
            This variable is used in the context of the "Update plot" button in Batch Analysis
        '''
        # Store constructor arguments (re-used for processing)
        self.analysisObject = analysisObject
        self.signals = WorkerSignals()

    @pyqtSlot()
    def run(self):       
        #Perform the competent analysis
        try:
            self.signals.updateProgressBar.emit([0,'percentage'])
            #Open file with vibration frequnecies of the EMM-ARM test
            modalIdentificationData = np.loadtxt(self.analysisObject.pathForFile, dtype='float', delimiter='\t')
            #Extract only the first mode vibration frequencies
            vibrationFrequencies = modalIdentificationData[:,1]
            #Create the vector that will store the predicted composite flexural stiffness
            self.analysisObject.modulusElasticity = np.zeros(len(vibrationFrequencies))
            #Correct ages accordingly to the instant of beggining of the test.
            #Result file is always in seconds
            self.analysisObject.ages = modalIdentificationData[:,0]+self.analysisObject.ageAtBeginningOfTest*60 

            #Compute geometrical and mechanical properties of the mould tube
            self.analysisObject.tubeMomentOfInertia = np.pi*((self.analysisObject.externalTubeDiameter**4)-(self.analysisObject.internalTubeDiameter**4))/64
            self.analysisObject.materialMomentOfInertia = np.pi*((self.analysisObject.internalTubeDiameter**4))/64
            self.analysisObject.tubeEmptyLinearMass = self.analysisObject.massOfEmptyTube/self.analysisObject.totalLengthOfTube
            self.analysisObject.tubeEmptyMassFreeLength = self.analysisObject.freeCantileverLengthEmptyTube*self.analysisObject.tubeEmptyLinearMass
            self.analysisObject.tubeModulusInitialGuess = (self.analysisObject.freeCantileverLengthEmptyTube**3)*(self.analysisObject.massAtTipEmptyTube+0.24*self.analysisObject.tubeEmptyMassFreeLength)*((self.analysisObject.frequencyEmptyTube*2*np.pi)**2)/(3*self.analysisObject.tubeMomentOfInertia) #Modulus given in Pa
            self.signals.updateProgressBar.emit([5,'percentage'])
            #Estimate the E-modulus of the mould tube from the transcental equation
            self.analysisObject.tubeFlexuralStiffness = auxEMMARM.solveCantileverTranscendentalEquation(self.analysisObject.tubeModulusInitialGuess*self.analysisObject.tubeMomentOfInertia, self.analysisObject.frequencyEmptyTube, self.analysisObject.tubeEmptyLinearMass, self.analysisObject.freeCantileverLengthEmptyTube, self.analysisObject.massAtTipEmptyTube)
            self.analysisObject.tubeModulus = self.analysisObject.tubeFlexuralStiffness/self.analysisObject.tubeMomentOfInertia
            #Properties of filled tube
            self.analysisObject.tubeFullLinearMass = self.analysisObject.massOfFilledTube/self.analysisObject.totalLengthOfTube
            self.analysisObject.tubeFullMassFreeLength = self.analysisObject.freeCantileverLength*self.analysisObject.tubeFullLinearMass

            #Store all parameters calculated for the current tube to save in a checking file for later validation of the calculations performed
            self.analysisObject.calculationDetails={
                'Mould section inertia (m4)':self.analysisObject.tubeMomentOfInertia,
                'Material section inertia (m4)':self.analysisObject.materialMomentOfInertia, 
                'Mould linear mass (kg/m)': self.analysisObject.tubeEmptyLinearMass, 
                'Total mass of empty mould free length (kg)': self.analysisObject.tubeEmptyMassFreeLength,
                'Initial guess of mould modulus (MPa)':self.analysisObject.tubeModulusInitialGuess,
                'Mould modulus (MPa)':self.analysisObject.tubeModulus.tolist(), 
                'Frequency of empty tube (Hz)': self.analysisObject.frequencyEmptyTube,  
                'Filled mould linear masss (kg/m)': self.analysisObject.tubeFullLinearMass, 
                'Total mass of filled mould free length (kg/m)': self.analysisObject.tubeFullMassFreeLength}

            self.signals.updateProgressBar.emit([10,'percentage'])
            progressStep = np.linspace(10+100/len(vibrationFrequencies),90,len(vibrationFrequencies))
            lastProgress = 10
            #Estimate flexural stiffness associated to every vibration frequency identified
            firstPoint=True
            for i, frequency in enumerate(vibrationFrequencies):
                currentProgressStep = int(progressStep[i])-lastProgress
                if frequency != 0:
                    if (firstPoint is True) and (self.analysisObject.dormantAgeThreshold is not None):
                        #If it is the first iteration and user set the parameter 'dormantAgeThreshold' it is because
                        #we need to find the proper EI that will make the first dormant times, obtained by visual inspection, equal to zero
                        #Module to solve the transcendental function to estimate E-modulus
                        self.signals.updateLogMessage.emit("Dormant age activated")
                        tubeFlexuralStiffnessFirstGuess = self.analysisObject.tubeFlexuralStiffness
                        self.signals.updateProgressBar.emit([int(lastProgress+currentProgressStep/3),'percentage'])
                        self.analysisObject.tubeFlexuralStiffness=auxEMMARM.findTubeFlexuralStiffnessFromDormantAge(tubeFlexuralStiffnessFirstGuess, self.analysisObject.freeCantileverLength, self.analysisObject.massAtTip, self.analysisObject.tubeFullMassFreeLength, self.analysisObject.tubeFullLinearMass, self.analysisObject.ages, vibrationFrequencies, self.analysisObject.dormantAgeThreshold)
                        #Estimate an initial guess based on a simplified equation
                        compositeFlexuralStiffnessInitialGuess = ((self.analysisObject.freeCantileverLength)**3)*(self.analysisObject.massAtTip+0.24*self.analysisObject.tubeFullMassFreeLength)*((frequency*2*np.pi)**2)/(3) #Modulus given in Pa
                        self.signals.updateProgressBar.emit([int(lastProgress+currentProgressStep/2),'percentage'])
                        compositeFlexuralStiffness = auxEMMARM.solveCantileverTranscendentalEquation(compositeFlexuralStiffnessInitialGuess, frequency, self.analysisObject.tubeFullLinearMass, self.analysisObject.freeCantileverLength, self.analysisObject.massAtTip)
                        self.analysisObject.modulusElasticity[i] = (compositeFlexuralStiffness-self.analysisObject.tubeFlexuralStiffness)/self.analysisObject.materialMomentOfInertia
                        firstPoint = False
                    else:
                        #If the above is not true, then we simply need to use the tube flexural stiffness estimated from the empty tests
                        #Estimate an initial guess based on a simplified equation
                        compositeFlexuralStiffnessInitialGuess = ((self.analysisObject.freeCantileverLength)**3)*(self.analysisObject.massAtTip+0.24*self.analysisObject.tubeFullMassFreeLength)*((frequency*2*np.pi)**2)/(3) #Modulus given in Pa
                        self.signals.updateProgressBar.emit([int(lastProgress+currentProgressStep/2),'percentage'])
                        compositeFlexuralStiffness = auxEMMARM.solveCantileverTranscendentalEquation(compositeFlexuralStiffnessInitialGuess, frequency, self.analysisObject.tubeFullLinearMass, self.analysisObject.freeCantileverLength, self.analysisObject.massAtTip)
                        self.analysisObject.modulusElasticity[i] = (compositeFlexuralStiffness-self.analysisObject.tubeFlexuralStiffness)/self.analysisObject.materialMomentOfInertia
                else:
                    self.analysisObject.modulusElasticity[i] = np.nan
                    self.analysisObject.ages[i] = np.nan
                self.signals.updateProgressBar.emit([int(lastProgress+currentProgressStep),'percentage'])
                lastProgress = lastProgress+currentProgressStep
            
            self.analysisObject.modulusElasticity = np.array([elem for elem in self.analysisObject.modulusElasticity if not(np.isnan(elem))])
            self.analysisObject.ages = np.array([elem for elem in self.analysisObject.ages if not(np.isnan(elem))])
            self.signals.updateGraph.emit(0)
            self.signals.updateProgressBar.emit([100,'percentage'])
            self.signals.updateProgressBar.emit([100,'Analysis complete'])
        except Exception as e:
            # Print the exception error message
            self.signals.updateProgressBar.emit([100,'percentage'])
            self.signals.updateProgressBar.emit([0,'Error has occurred'])
            logMessage = ">{0}: An exception occurred. This may be due to bad input. Exception description: \n {1}".format(datetime.datetime.now(),traceback.format_exc())
            self.signals.updateLogMessage.emit(logMessage)

def main():

    app = QtWidgets.QApplication(sys.argv)
    main = ttsp_mainWindow()
    main.show()
    sys.exit(app.exec())

if __name__ == '__main__':
    main()