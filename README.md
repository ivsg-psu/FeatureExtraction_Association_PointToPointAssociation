# FeatureExtraction_Association_PointToPointAssociation

<!-- PROJECT LOGO -->
<br>
<p align="center">
  <h2 align="center">
    FeatureExtraction_Association_PointToPointAssociation
  </h2>
  <pre align="center">
        <img src=".\Images\PointToPointAssociation.jpg" alt="main mapgen picture" width="767" height="427">
        <!-- figcaption>Fig.1 - The typical progression of map generation.</figcaption -->
        <font size="-2">Photo by <a href="https://unsplash.com/@luism_arias?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">luis arias</a> on <a href="https://unsplash.com/photos/xyrz9dAGe6A?utm_source=unsplash&utm_medium=referral&utm_content=creditCopyText">Unsplash</a>
    </font>
  </pre>
</p>


<p align="left">
  MATLAB code implementation of a series of functions that associate spatial
  data. Specifically, functions are provided to determine matches between data
  sets of (X,Y) points, and store and compare groups of associated points.
</p>
<p align="center
">
    <br />
    <a href="https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation"><strong>Explore the docs »</strong></a>
    <br/>
    <a href="https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation/tree/main/Documents">View Demo</a>
    ·
    <a href="https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation/issues">Report Bug</a>
    ·
    <a href="https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation/issues">Request Feature</a>
    <br />
</p>



<!-- TABLE OF CONTENTS -->
<details open="open">
  <summary><h2 style="display: inline-block">Table of Contents</h2></summary>
  <ol>
    <li>
      <a href="#about-the-project">About The Project</a>
    </li>
    <li>
      <a href="#getting-started">Getting Started</a>
      <ul>
        <li><a href="#installation">Installation</a></li>
      </ul>
    </li>
    <li>
      <a href="#structure">Repo Structure</a>
      <ul>
        <li><a href="#directories">Top-Level Directories</a></li>
        <li><a href="#dependencies">Dependencies</a></li>
      </ul>
    </li>
    <li><a href="#demos">Demos</a></li>
    <li>
    <a href="#functions">Functions</a>
    <ul>
        <li>
        <a href="#point-set-association-functions">Point-Set Association Functions</a>
         <ul>
         <li><a href="#fcn_p2p_pointsplotsetsxy">fcn_P2P_pointsPlotSetsXY</a></li>
          <li><a href="#fcn_p2p_pointsfillpointsamplesets">fcn_P2P_pointsFillPointSampleSets</a></li>
          <li><a href="#fcn_p2p_pointsfillpointsetviauserinputs">fcn_P2P_pointsFillPointSetViaUserInputs</a></li>
          <li><a href="#fcn_p2p_pointsadjustpointsetstatistics">fcn_P2P_pointsAdjustPointSetStatistics</a></li>
          <li><a href="#fcn_p2p_pointsaddradialnoise">fcn_P2P_pointsAddRadialNoise</a></li>
          <li><a href="#fcn_p2p_pointscalcpairstatistics">fcn_P2P_pointsCalcPairStatistics</a></li>
          <li><a href="#fcn_p2p_pointspairxydata">fcn_P2P_pointsPairXYdata</a></li>
          <li><a href="#script_associatepointsincremental">script_AssociatePointsIncremental</a></li>
        </ul>
        </li>
        <li><a href="#patch-functions">Patch Functions</a></li>
      </ul>
    </li>
    <li><a href="#usage">Usage</a></li>
    <li><a href="#making-a-release">Making a release</a></li>
    <li><a href="#release-notes">Release notes</a></li>
    <li><a href="#license">License</a></li>
    <li><a href="#contact">Contact</a></li>
  </ol>
</details>


***
<!-- ABOUT THE PROJECT -->
## About The Project

<!--[![Product Name Screen Shot][product-screenshot]](https://example.com)-->

  MATLAB code implementation of a series of functions that associate spatial
  data. Specifically, functions are provided to determine matches between data
  sets of (X,Y) points, and store and compare groups of associated points.

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>

***

<!-- GETTING STARTED -->
## Getting Started

To get a local copy up and running follow these simple steps.

### Installation

1. Make sure to run MATLAB R2025b or later: this is the release the code is tested on. Two MATLAB toolboxes are needed: the Statistics and Machine Learning Toolbox (to pair points and to add noise), and the Mapping Toolbox (to check a straight path for collisions).

2. Clone the repo
   ```sh
   git clone https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation.git
   ```

3. Run the main code in the root of the folder (script_demo_P2P.m). The first run downloads the latest release of each library listed in dependencies.json, unzips each into its own folder under .\Utilities, and adds those folders to the MATLAB path. An internet connection is needed for this first run. Later runs use the libraries already there. To force a fresh install, delete the Utilities folder and run the script again.

4. Confirm it works! If the code works, the script runs without errors, then opens a menu of demos in its own window (see <a href="#demos">Demos</a>).

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>

***

<!-- STRUCTURE OF THE REPO -->
## Structure
### Directories
The following are the top level directories within the repository:
<ul>
	<li>Archive: Old files, kept for reference. It is not on the MATLAB path. See Archive/README_ARCHIVE.md.</li>
	<li>Data: Small sets of points used by the demos and tests, described in Data/README_DATA.md.</li>
	<li>DemoScripts: The demos, run from the menu of the main demo script.</li>
	<li>Documents: Descriptions of the functionality and usage of the various MATLAB functions and scripts in the repository, with one explanation file per demo.</li>
	<li>Functions: The majority of the code for the point and patch association functionalities are implemented in this directory. All functions as well as test scripts are provided.</li>
	<li>Images: The images used by this README and the documents.</li>
	<li>Installer: The function that downloads and installs the libraries, a copy from DebugTools.</li>
	<li>Utilities: Made by the first run of the main demo script. Holds the libraries this repository uses, one folder per library. It is not part of the repository.</li>
</ul>

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>

***

### Dependencies

The libraries this repository uses are listed in dependencies.json, at its root:

* [GeometryClass](https://github.com/ivsg-psu/PathPlanning_GeomTools_GeomClassLibrary) - used to check a circular path for collisions.

* [PathClass](https://github.com/ivsg-psu/PathPlanning_PathTools_PathClassLibrary) - used to plot lane markers and trajectories.

They are installed by running the main demo script, each at its latest release. The installer also installs [DebugTools](https://github.com/ivsg-psu/Errata_Tutorials_DebugTools), which it uses itself, and any library that these libraries list.

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>

***

<!-- DEMOS -->
## Demos

script_demo_P2P opens a menu of demos. Click one, or type its number. Each plays as panels in one figure, with buttons to step back and forward, pause, and change speed. Each has an explanation file:

| Demo | Shows | Explanation |
|---|---|---|
| 1 | Plot sets of points | [plotSets](Documents/Documentation_P2P_DemoExplanation_plotSets.md) |
| 2 | Shift a set of points, then measure the shift | [measureShift](Documents/Documentation_P2P_DemoExplanation_measureShift.md) |
| 3 | Add random noise to points, two ways | [addNoise](Documents/Documentation_P2P_DemoExplanation_addNoise.md) |
| 4 | Pair the points of two sets, within a chosen distance | [pairPoints](Documents/Documentation_P2P_DemoExplanation_pairPoints.md) |
| 5 | Match map points to seen points along a drive | [followPath](Documents/Documentation_P2P_DemoExplanation_followPath.md) |
| 6 | Drive through a construction zone, then check its barrels against a map | [constructionSite](Documents/Documentation_P2P_DemoExplanation_constructionSite.md) |

Making points with mouse clicks is not in the menu: run script_test_fcn_P2P_pointsFillPointSetViaUserInputs to try it.

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>

***

<!-- FUNCTION DEFINITIONS -->
## Functions
The majority of the code for the point association functionalities are implemented in this directory. All functions as well as test scripts are provided.

Functions for points start with fcn_P2P_points, and functions for objects with fcn_P2P_patch. Optional inputs are given by name, in any order, for example FigNum=3. In the formats below they are in round brackets, which are not typed. Every function accepts FigNum=-1, a fast mode that skips the input checks.

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>
***

### Point-Set Association Functions
<ul>
	<li>fcn_P2P_pointsFillPointSampleSets: a function to load some sample data sets to use for testing the other functions</li>
	<li>fcn_P2P_pointsFillPointSetViaUserInputs: a function that allows a user to create (X,Y) point sets by clicking in a figure with the mouse</li>
	<li>fcn_P2P_pointsPlotSetsXY: a function that plots (X,Y) point sets with various options</li>
	<li>fcn_P2P_pointsPairXYdata: a function that associates the mutually closest points in two different point sets and returns the pairs as well as points which don't have an obvious mutual pair, in both directions</li>
	<li>fcn_P2P_pointsCalcPairStatistics: a function that calculates the statistics for paired sets of points, returning RMS deviation, variance in point locations, and the offset between the centroids of the two point sets (a measurement of the systematic "shift" between two point sets)</li>
	<li>fcn_P2P_pointsAdjustPointSetStatistics: a function to add 2D Gaussian noise and/or bias to a point set (e.g. to simulate sensor noise or bias) </li>
    <li>fcn_P2P_pointsAddRadialNoise: Adds radial noise to the datasets using R (radius of max noise) </li>
	<li>fcn_P2P_pointsPlotLaneMarkers, fcn_P2P_pointsPlotTrajectoryFromPath: plot lane markers, or a line on each side, along a path</li>
	<li>fcn_P2P_pointsCheckInputsToFunctions: checks that a variable has the form a function expects</li>
</ul>

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>

***

#### fcn_P2P_pointsPlotSetsXY

Plots the XY positions of all datasets existing in a data structure. This function is used to plot the data in the cell arrays.

FORMAT: 
```MATLAB
      h = fcn_P2P_pointsPlotSetsXY(datasets, (FigNum=figNum))
```
**INPUTS:**

datasets: a cell array with one N x 2 matrix per data set, with one 
[X Y] row per point:

    datasets{i_set}(:,1)   the X values
    datasets{i_set}(:,2)   the Y values

FigNum is an optional input: the number of the figure to plot in. Without it, a new figure is opened.

Note that i_set denotes a data set structure. Each set can be
plotted separately and all the dataset can also be plotted in the same figure.  

**OUTPUTS:**

h: the handles of the plotted sets, one per set

**Examples:**

```MATLAB
% Example 1
% Plots XY positions of one dataset
figNum = 8;

dataset = {};

dataset{1} = [1,21;
              2,2;
              3,3;
              4,1;
              5,4;
              6,32;
              7,0.5];

fcn_P2P_pointsPlotSetsXY(dataset, FigNum=figNum)
title('fcn_P2P_pointsPlotSetsXY: Example plotting XY positions of one dataset','Interpreter','none')
```
<pre align="center">
  <img src=".\Images\fcn_P2P_pointsPlotSetsXY_Ex1.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Example plotting XY positions of one dataset.</figcaption>
</pre>

```MATLAB
% Example 2
% Plots XY positions of three datasets

figNum = 9;

dataset2 = {};
dataset2{1} = [1,21;
              2,2;
              3,3;
              4,1;
              5,4;
              6,32;
              7,0.5];

dataset2{2} = dataset{1}*1.8+0.3;

dataset2{3} = [9,2;
              8,0;
              2,5;
              1,1;
              6,4;
              10,31;
              2,1];

fcn_P2P_pointsPlotSetsXY(dataset2, FigNum=figNum)
title('fcn_P2P_pointsPlotSetsXY: Example plotting XY positions of three datasets','Interpreter','none')
```
<pre align="center">
  <img src=".\Images\fcn_P2P_pointsPlotSetsXY_Ex2.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Example plotting XY positions of three datasets.</figcaption>
</pre>

```MATLAB
% Example 3
% Plots from a sample data set inside fcn_P2P_pointsFillPointSampleSets

figNum = 10;
datasets3 = fcn_P2P_pointsFillPointSampleSets;

fcn_P2P_pointsPlotSetsXY(datasets3, FigNum=figNum);
title('fcn_P2P_pointsPlotSetsXY: Example plotting sample data set inside fcn_P2P_pointsFillPointSampleSets','Interpreter','none')
for i_set = 1:length(datasets3)
    text(datasets3{i_set}(1,1),datasets3{i_set}(1,2),'Start');
end

```
<pre align="center">
  <img src=".\Images\fcn_P2P_pointsPlotSetsXY_Ex3.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption> Example plotting sample data set in fcn_P2P_pointsFillPointSampleSets.</figcaption>
</pre>

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>
***

#### fcn_P2P_pointsFillPointSampleSets

Produces pre-defined sample datasets or loads an existing dataset from a
file.

FORMAT:

```MATLAB
      datasets_array = fcn_P2P_pointsFillPointSampleSets((FileName=fileName), (FigNum=figNum))
```
INPUTS:

(OPTIONAL INPUTS)
FileName: a file name from which to load data

FigNum: the number of a figure to plot the sets in

OUTPUTS:

datasets_array: an cell array of datasets

**Examples:** 

```MATLAB
% Setup
% Call the function to fill in an array of "dataset" type
datasets_array = fcn_P2P_pointsFillPointSampleSets;


% Example 1
% We can save one of these as a single "dataset"
figNum = 1;
single_path = {datasets_array{1}};

fcn_P2P_pointsPlotSetsXY(single_path, FigNum=figNum);
text(single_path{1}(1,1),single_path{1}(1,2),'Start');
title('fcn_P2P_pointsPlotSetsXY: Example plotting of one dataset ','Interpreter','none')  
```
<pre align="center">
  <img src=".\Images\fcn_P2P_pointsFillPointSampleSets_Ex1.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Plot for the 1st dataset in fcn_P2P_pointsFillPointSampleSets.</figcaption>
</pre>

```MATLAB

% Example 2
% illustrating the different XY points on different plots

for i_set = 1:length(datasets_array)
    figNum = i_set+1;
    fcn_P2P_pointsPlotSetsXY(datasets_array(i_set), FigNum=figNum);
    text(datasets_array{i_set}(1,1),datasets_array{i_set}(1,2),'Start');
    title(sprintf('fcn_P2P_pointsPlotSetsXY: Example plotting of dataset: %.0d',i_set),'Interpreter','none'); 
end

```
<pre align="center">
  <img src=".\Images\fcn_P2P_pointsFillPointSampleSets_Ex2_1.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Plot for the 1st dataset in fcn_P2P_pointsFillPointSampleSets.</figcaption>
  
</pre>

<pre align="center">
  <img src=".\Images\fcn_P2P_pointsFillPointSampleSets_Ex2_2.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Plot for the 2nd dataset in fcn_P2P_pointsFillPointSampleSets.</figcaption>
</pre>

<pre align="center">
  <img src=".\Images\fcn_P2P_pointsFillPointSampleSets_Ex2_3.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Plot for the 3rd dataset in fcn_P2P_pointsFillPointSampleSets.</figcaption>
</pre>

```MATLAB
figNum = 5;
fcn_P2P_pointsPlotSetsXY(datasets_array, FigNum=figNum);
title('fcn_P2P_pointsPlotSetsXY: Example plotting of all datasets in one call','Interpreter','none')


```

<pre align="center">
  <img src=".\Images\fcn_P2P_pointsFillPointSampleSets_Ex3.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Plot for the all the datasets in fcn_P2P_pointsFillPointSampleSets.</figcaption>
</pre>

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>
***

#### fcn_P2P_pointsFillPointSetViaUserInputs

A function for the user to click on the figure to generate XY data.
Points are collected and plotted until the user double clicks. If the
user right-clicks anywhere in the plot, the last point is deleted. Once
the user double-clicks, the results are output from the function.

FORMAT:

```MATLAB
     dataXY = fcn_P2P_pointsFillPointSetViaUserInputs((FigNum=figNum))
```

**INPUTS:**

(OPTIONAL INPUTS)
FigNum: an integer specifying which figure to use

**OUTPUTS:**

dataXY: matrix (Nx2) representing the X and Y points that the user
clicked on the map

**Examples:** 

```MATLAB
% Shows step by step instructions about using function

figNum = 6;
h = figure(figNum);
hold on;

num_iterations = input('How many point sets do you want to create? [Hit enter for default of 3]:','s');
if isempty(num_iterations)
    num_iterations = 3;
else
    num_iterations = str2double(num_iterations);
end
fprintf(1,'\n Filling in %.0d point sets.\n',num_iterations);
fprintf(1,'Instructions: \n');
fprintf(1,'Left click on the plot to create points. \n');
fprintf(1,'Right click on the plot to remove points \n');
fprintf(1,'Double click on the plot to end the set creation. \n');
fprintf(1,'When the last set is completed, another plot will be created to show results. \n');
```
<pre align="center">
  <img src=".\Images\fcn_P2P_pointsFillPointSetViaUserInputs_Ex1_1.png" alt="fcn_P2P_pointsFillPointSampleSets picture" width="500" height="100">
  <figcaption>Instructions and selecting number of point sets to create.</figcaption>
</pre>

```MATLAB
    
% Initialize the paths_array
clear point_array
point_array{num_iterations} = [0 0];
for i_set = 1:num_iterations
    
    % Set the title header
    UserData.title_header = sprintf('Set %.0d of %.0d',i_set,num_iterations);
    
    % Save the results
    set(gcf,'UserData',UserData);
    
    pointsXY = fcn_P2P_pointsFillPointSetViaUserInputs(FigNum=figNum);
    title('fcn_P2P_pointsFillPointSetViaUserInputs: Plotting the points via user inputs','Interpreter','none')
    point_array{i_set} = pointsXY;
end
```
<pre align="center">
  <img src=".\Images\fcn_P2P_pointsFillPointSetViaUserInputs_Ex1_2.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Plotting the set1 points via user inputs.</figcaption>
</pre>

<pre align="center">
  <img src=".\Images\fcn_P2P_pointsFillPointSetViaUserInputs_Ex1_3.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Plotting the set2 points via user inputs.</figcaption>
</pre>

```MATLAB
clear data, close;
% Plot the results
figNum = 7;
fcn_P2P_pointsPlotSetsXY(point_array, FigNum=figNum);
title('Plotting the point array (points plotted via user inputs) in a new figure','Interpreter','none')

```
<pre align="center">
  <img src=".\Images\fcn_P2P_pointsFillPointSetViaUserInputs_Ex2.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Plotting the point array (points plotted via user inputs).</figcaption>
</pre>

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>
***

#### fcn_P2P_pointsAdjustPointSetStatistics

Adjusts the XY positions of all datasets existing in a data structure by
the provided values of bias, noise mean and noise variance.

FORMAT: 

```MATLAB
      datasets = fcn_P2P_pointsAdjustPointSetStatistics(datasets,bias,noiseMean,noiseVariance, (FigNum=figNum))
```
**INPUTS:**

datasets: a cell array with one N x 2 matrix per data set, with one 
[X Y] row per point:
<ul>
  datasets{i_set}(:,1), the X values
    
  datasets{i_set}(:,2), the Y values
</ul>
Note that i_set addresses a particular data set structure. Each set
will be modified separately.

<ul>

bias: a matrix that defines constant X and Y offsets for each data 
        set, hence an N x 2 matrix where N is the number of data sets

noiseMean: a matrix that defines the X and Y means for the noise
          to be added to each of the each data sets, hence N x 2

noiseVariance: a matrix that defines the X and Y variance for the
              noise to be added to each of the each data sets, hence N x 2
</ul>

**OUTPUTS:**

datasets: the input datasets will be modified and returned

**Examples:** 

```MATLAB
% Load some test data sets
origXYdatasets = fcn_P2P_pointsFillPointSampleSets;
biasx = -2.2;
biasy = 1.2;

noiseMean = zeros(1,2);
noiseVariance = zeros(1,2);
%Corrupt one set of test data with only a systematic bias (for each)
biasedXYdataset = fcn_P2P_pointsAdjustPointSetStatistics(origXYdatasets(1),[biasx biasy],noiseMean,noiseVariance);

% Plotting the original data and biased data
% fh(1) = figure;
figNum = 12;
figure(figNum)
clf;
axis equal
grid on
xlabel('x [m]')
ylabel('y [m]')
    
horig(1) = fcn_P2P_pointsPlotSetsXY(origXYdatasets(1), FigNum=figNum)
set(horig(1),'color','blue');
hcorr(1) = fcn_P2P_pointsPlotSetsXY(biasedXYdataset, FigNum=figNum)
set(hcorr(1),'marker','*')
set(hcorr(1),'color','blue');
legend([horig(1) hcorr(1)],{'Original data','Biased data'})
title('fcn_P2P_pointsAdjustPointSetStatistics: Plot of the original and biased datasets','Interpreter','none');
```
<pre align="center">
  <img src=".\Images\fcn_P2P_pointsAdjustPointSetStatistics.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Plot of the original and biased datasets.</figcaption>
</pre>

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>
***

#### fcn_P2P_pointsAddRadialNoise

Adds radial noise to the datasets using R (radius of max noise)

FORMAT: 
```MATLAB
      datasets_out = fcn_P2P_pointsAddRadialNoise(datasets, noiseRadius, (NoiseType=noiseType), (FigNum=figNum))
```
**INPUTS:**

datasets: a cell array with one N x 2 matrix per data set, with one 
[X Y] row per point:
<ul>
  datasets{i_set}(:,1), the X values

  datasets{i_set}(:,2), the Y values
</ul>
Note that i_set addresses a particular data set structure. Each set
will be modified separately.
noiseRadius: radius of max noise (R)


OPTIONAL INPUTS:

NoiseType: 1 (default) for a distance from 0 to R, all equally likely; 2 for a distance from a bell curve with R as its standard deviation

FigNum: figure number

**OUTPUTS:**

datasets_out: the input datasets will be modified and returned

**Examples:**
```MATLAB
% Load some test data sets
origXYdatasets = fcn_P2P_pointsFillPointSampleSets;

% Example 1
% shows addition of radial noise

figNum = 14;
new_set1 = {[0.0 0.0]};


RadiusMaxNoise = 0.5;
for i =  1:100
    datasets_out = fcn_P2P_pointsAddRadialNoise(new_set1,RadiusMaxNoise);
    fcn_P2P_pointsPlotSetsXY(new_set1, FigNum=figNum);
    fcn_P2P_pointsPlotSetsXY(datasets_out, FigNum=figNum);
    title('fcn_P2P_pointsAddRadialNoise: Demonstrates the addition of radial noise','Interpreter','none');
    axis([-1 1 -1 1])
    axis square
end
```
<pre align="center">
  <img src=".\Images\fcn_P2P_pointsAddRadialNoise_Ex1.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Demonstrates the addition of radial noise.</figcaption>
</pre>

```MATLAB
% Example 2
% Addition of radial noise for one data set

figNum = 15;
RadiusMaxNoise = 1;
new_set2 = {origXYdatasets{1}}; %#ok<CCAT1> 
datasets_out2 = fcn_P2P_pointsAddRadialNoise(new_set2,RadiusMaxNoise);
fcn_P2P_pointsPlotSetsXY(new_set2, FigNum=figNum); 
fcn_P2P_pointsPlotSetsXY(datasets_out2, FigNum=figNum);
title('fcn_P2P_pointsAddRadialNoise: Adding noise to the one of the datasets','Interpreter','none')
```
<pre align="center">
  <img src=".\Images\fcn_P2P_pointsAddRadialNoise_Ex2.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Adding noise to the one of the datasets.</figcaption>
</pre>

```MATLAB
% Example 3
% Addition of radial noise for one data set
figNum = 16;
RadiusMaxNoise = 1;

new_set3 = origXYdatasets;
datasets_out3 = fcn_P2P_pointsAddRadialNoise(new_set3,RadiusMaxNoise);
fcn_P2P_pointsPlotSetsXY(new_set3, FigNum=figNum);
fcn_P2P_pointsPlotSetsXY(datasets_out3, FigNum=figNum);
title('fcn_P2P_pointsAddRadialNoise: Adding noise to all the datasets','Interpreter','none')

```
<pre align="center">
  <img src=".\Images\fcn_P2P_pointsAddRadialNoise_Ex3.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Adding noise to all the datasets.</figcaption>
</pre>

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>

***

#### fcn_P2P_pointsCalcPairStatistics

Calculates the statistics of the errors between two sets of paired XY
data points and an overall X,Y map shift to match the centroids of the
data sets.

FORMAT:

```MATLAB
      [errRMS,errVar,meanShift] = fcn_P2P_pointsCalcPairStatistics(pairedXYdata, (FigNum=figNum))
```
**INPUTS:**

pairedXYdata: an N x 4 matrix with [X1 Y1 X2 Y2] data in each row.

**OUTPUTS:**
<ul>

  errRMS: the RMS distances associated with the point-to-point match errors.     
  

  errVar: the variance in the point-to-point match error distances.
 
  meanShift: the [X Y] shift that would cause the centroids of the
            two data sets to match.
</ul>

**Examples**

```MATLAB
% Plotting a sine wave
t=0:0.01:1; 
f=1; 
x=sin(2*pi*f*t);

figure(88); 
plot(t,x,'LineWidth',1.5);
title('Sinusoidal wave with a frequency of 1 Hz','Interpreter','none');
```
<pre align="center">
  <img src=".\Images\fcn_P2P_pointsCalcPairStatistics_Ex1.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Sinusoidal wave with a frequency of 1 Hz.</figcaption>
</pre>

```MATLAB

% creating a dataset using t and x values 
data_set = [t;x]';

% chainging the data set into cell array
XYdata = {data_set};

% Adding bias to XYdata
biasx = -2.3;
biasy = 0.9;

noiseMean = zeros(1,2);
noiseVariance = zeros(1,2);

biasedXYdata = fcn_P2P_pointsAdjustPointSetStatistics(XYdata,[biasx biasy],noiseMean,noiseVariance);


% Plotting the original and biased data on the same figure
figNum = 21;
figure(figNum)
axis equal
grid on
xlabel('t')
ylabel('x')

Orig = fcn_P2P_pointsPlotSetsXY(XYdata, FigNum=figNum);
set(Orig,'color','blue');
biaS = fcn_P2P_pointsPlotSetsXY(biasedXYdata, FigNum=figNum);
set(biaS,'marker','*')
set(biaS,'color','blue');

legend([Orig biaS],{'Original data','Biased data'})
title('fcn_P2P_pointsAdjustPointSetStatistics: Plot of the original and biased datasets','Interpreter','none');

% Run the statistics on the original and biased data

OrignBiasData = [XYdata{1},biasedXYdata{1}];

[errRMS,errVar,meanShift] = fcn_P2P_pointsCalcPairStatistics(OrignBiasData);

fprintf(1,'\n The RMS error is %.4f. \n',errRMS);
fprintf(1,'The variance is %.4f. \n',errVar);
fprintf(1,'The meanShift is %.4f. \n',meanShift);

```
<pre align="center">
  <img src=".\Images\fcn_P2P_pointsCalcPairStatistics_Ex2.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Plot of the original and biased datasets.</figcaption>
</pre>

```MATLAB

% Noisy data
RadiusMaxNoise = 0.5;
NoisyXYData = fcn_P2P_pointsAddRadialNoise(XYdata,RadiusMaxNoise);

axis equal
grid on
figNum = 51;    
Orig = fcn_P2P_pointsPlotSetsXY(XYdata, FigNum=figNum);
set(Orig,'color','blue');
noisY = fcn_P2P_pointsPlotSetsXY(NoisyXYData, FigNum=figNum);
set(noisY,'marker','*')
set(noisY,'color','red')

legend([Orig noisY],{'Original data','Noisy data'})
title('fcn_P2P_pointsAddRadialNoise: Plot of the original and noisy datasets','Interpreter','none');

OrignNoisyData = [XYdata{1},NoisyXYData{1}];

[errRMS,errVar,meanShift] = fcn_P2P_pointsCalcPairStatistics(OrignNoisyData);

fprintf(1,'\n The RMS error is %.4f. \n',errRMS);
fprintf(1,'The variance is %.4f. \n',errVar);
fprintf(1,'The meanShift is %.4f. \n',meanShift);

```
<pre align="center">
  <img src=".\Images\fcn_P2P_pointsCalcPairStatistics_Ex3.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Plot of the original and noisy datasets.</figcaption>
</pre>

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>

***

#### fcn_P2P_pointsPairXYdata

Determines the closest pairs of matching X,Y data points from two
different data sets of (potentially) different length. The algorithm uses
a "mutual" pairing approach, where the nearest neighbor point is computed
for each point in each data set and then the matches between the closest
points are paired up. The matched pairs are listed in a single matrix,
followed by unmatched pairs from data set A and then data set B. The
unmatched data points are padded with NaN values. The number of matched
points as well as number of unmatched points from data set A and data set
B are returned.

FORMAT:
```MATLAB
      [pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_P2P_pointsPairXYdata(xyDataA, xyDataB, (MaxDistance=maxDistance), (FigNum=figNum))
```

**INPUTS:**

xyDataA: an N x 2 matrix with [X Y] data in each row.

xyDataB: an N x 2 matrix with [X Y] data in each row.

(OPTIONAL INPUTS)
MaxDistance: a maximum radius outside of which to reject matched pairs

FigNum: the number of a figure to plot the pairs in

**OUTPUTS:**

pairedXYdata: an N x 4 matrix with [X1 Y1 X2 Y2] data in each row

numMatches: the number of mutual matches in data sets A and B

nonMatchesA: the number of points in data set A without a mutual match

nonMatchesB: the number of points in data set B without a mutual match

**Examples**
```MATLAB
% Load up some data (simple xy points for now)
load testDatasetVehicle.mat

% Call the pairing function to obtain the matrix of paired XY data without
% a limiting radius
%[pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_P2P_pointsPairXYdata(xyData{1},xyData{2});

% Define a maximum radius within which to consider data points as pairs
pairRadius = 1.0;

% Call the pairing function to obtain the matrix of paired XY data
[pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_P2P_pointsPairXYdata(xyData{1},xyData{2}, MaxDistance=pairRadius);


% Now plot the matches with stars in various colors (to identify the pairs)
figure(11);
clf
hold on
quiver(pairedXYdata(:,1),pairedXYdata(:,2),pairedXYdata(:,3)-pairedXYdata(:,1),pairedXYdata(:,4)-pairedXYdata(:,2),0,'k','linewidth',1)

for i = 1:numMatches
    plot([pairedXYdata(i,1) pairedXYdata(i,3)],[pairedXYdata(i,2) pairedXYdata(i,4)],'*')
end
% Also plot the non-matches in data set A with circles in various colors
for i = 1+numMatches:nonMatchesA+numMatches
    plot(pairedXYdata(i,1),pairedXYdata(i,2),'o')
end
% Lastly, plot the non-matches in data set B with squares in various colors
for i = 1+numMatches+nonMatchesA:nonMatchesA+numMatches+nonMatchesB
    plot(pairedXYdata(i,3),pairedXYdata(i,4),'d')
end

title('fcn_P2P_pointsPairXYdata: Pairing the nearest points','Interpreter','none')
```
<pre align="center">
  <img src=".\Images\fcn_P2P_pointsPairXYdata_Ex1.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Pairing the nearest points.</figcaption>
</pre>

```MATLAB
% Load up some data (simple xy points for now)
load testDatasetVehicle.mat

% Call the pairing function to obtain the matrix of paired XY data without
% a limiting radius
%[pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_P2P_pointsPairXYdata(xyData{1},xyData{2});

% Define a maximum radius within which to consider data points as pairs
pairRadius = 3.0;

% Call the pairing function to obtain the matrix of paired XY data
[pairedXYdata, numMatches, nonMatchesA, nonMatchesB] = fcn_P2P_pointsPairXYdata(xyData{1},xyData{2}, MaxDistance=pairRadius);


% Now plot the matches with stars in various colors (to identify the pairs)
figure(11);
clf
hold on
quiver(pairedXYdata(:,1),pairedXYdata(:,2),pairedXYdata(:,3)-pairedXYdata(:,1),pairedXYdata(:,4)-pairedXYdata(:,2),0,'k','linewidth',1)

for i = 1:numMatches
    plot([pairedXYdata(i,1) pairedXYdata(i,3)],[pairedXYdata(i,2) pairedXYdata(i,4)],'*')
end
% Also plot the non-matches in data set A with circles in various colors
for i = 1+numMatches:nonMatchesA+numMatches
    plot(pairedXYdata(i,1),pairedXYdata(i,2),'o')
end
% Lastly, plot the non-matches in data set B with squares in various colors
for i = 1+numMatches+nonMatchesA:nonMatchesA+numMatches+nonMatchesB
    plot(pairedXYdata(i,3),pairedXYdata(i,4),'d')
end

title('fcn_P2P_pointsPairXYdata: Pairing the nearest points for larger pairRadius','Interpreter','none')
```
<pre align="center">
  <img src=".\Images\fcn_P2P_pointsPairXYdata_Ex2.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Pairing the nearest points for larger pairRadius.</figcaption>
</pre>

```MATLAB
CalcpairedXYdata = pairedXYdata(1:numMatches,:);

% Run the statistics on the paired data
[errRMS,errVar,meanShift] = fcn_P2P_pointsCalcPairStatistics(CalcpairedXYdata);

fprintf(1,'\n The RMS error is %.4f. \n',errRMS);
fprintf(1,'The variance is %.4f. \n',errVar);
fprintf(1,'The meanShift is %.4f. \n',meanShift);


% Post-process the shift to extract a distance and an angle for easy visual
% checking of the data
shiftDist = norm(meanShift,2);
shiftAngle = atan2(meanShift(2),meanShift(1));

% Load some test data sets
origXYdatasets = fcn_P2P_pointsFillPointSampleSets;
biasx = -1.2;
biasy = 0.6;

noiseMean = zeros(1,2);
noiseVariance = zeros(1,2);
%Corrupt one set of test data with only a systematic bias (for each)
biasedXYdataset = fcn_P2P_pointsAdjustPointSetStatistics(origXYdatasets(1),[biasx biasy],noiseMean,noiseVariance);


% Call the pairing function to obtain pair the original data with the
% biased data
[pairedXYdataBias, numMatchesBias, nonMatchesABias, nonMatchesBBias] = fcn_P2P_pointsPairXYdata(origXYdatasets{1},biasedXYdataset{:});

% Calculate the statistics for the biased data set relative to the original
[errRMSBias,errVarBias,meanShiftBias] = fcn_P2P_pointsCalcPairStatistics(pairedXYdataBias(1:numMatchesBias,:));

% fh(1) = figure;
figNum = 12;
figure(figNum)
set(gcf,'Position',[100 100 1200 500])
clf;
% Plot to provide a visual inspection of the bias
subplot(1,2,1)

grid on
xlabel('x [m]')
ylabel('y [m]')
    
horig(1) = fcn_P2P_pointsPlotSetsXY(origXYdatasets(1), FigNum=figNum);
set(horig(1),'color','blue');
hcorr(1) = fcn_P2P_pointsPlotSetsXY(biasedXYdataset, FigNum=figNum);
set(hcorr(1),'marker','*')
set(hcorr(1),'color','blue');
legend([horig(1) hcorr(1)],{'Original data','Biased data'})

subplot(1,2,2)
% Plotting original data paired with biased data
% figure(13);
% clf

grid on
hold on
xlabel('x [m]')
ylabel('y [m]')
quiver(pairedXYdataBias(:,1),pairedXYdataBias(:,2),pairedXYdataBias(:,3)-pairedXYdataBias(:,1),pairedXYdataBias(:,4)-pairedXYdataBias(:,2),0,'k','linewidth',1)
for i = 1:size(pairedXYdataBias,1)
    plot([pairedXYdataBias(i,1) pairedXYdataBias(i,3)],[pairedXYdataBias(i,2) pairedXYdataBias(i,4)],'*')
end

sgtitle('fcn_P2P_pointsPairXYdata with Bias: Plotting the biased dataset and pairing the biased datatset with original','Interpreter','none')
```
<pre align="center">
  <img src=".\Images\fcn_P2P_pointsPairXYdata_Ex3.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="600" height="300">
  <figcaption>Plotting the biased dataset and pairing the biased datatset with original.</figcaption>
</pre>


<a href="#featureextraction_association_pointtopointassociation">Back to top</a>
***

#### script_AssociatePointsIncremental

This script simulates a vehicle following a trajectory by detecting the nearest points usings KNN algoorithm. It is kept in the Archive folder, which is not on the MATLAB path; demo 5 of the demo menu shows the same with this library's functions.

```MATLAB
clear all
close all

% define the dot product
dot = @(x,y) x(:)'*y(:);

% Assign a region of interest around the rover
ROIradius = 10;

% Assign a radial standard deviation value
sigma = 3; % meters

load testDatasetVehicle.mat

figure(1)
clf
hold on
for i = 1:length(xyData{1})
    plot(xyData{1}(i,1),xyData{1}(i,2),'b.','Markersize',20,'Markerfacecolor','white');
    %text(xyData{1}(i,1)+2,xyData{1}(i,2),sprintf('%d',i))
end
for i = 1:length(xyData{2})
    plot(xyData{2}(i,1),xyData{2}(i,2),'r.','Markersize',20,'Markerfacecolor','white');
    %text(xyData{2}(i,1)+2,xyData{2}(i,2),sprintf('%d',i))
end
for i = 1:length(xyData{3})
    plot(xyData{3}(i,1),xyData{3}(i,2),'kd','Markersize',10,'Markerfacecolor','white');
end
```
<pre align="center">
  <img src=".\Images\script_AssociatePointsIncremental_Ex1.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="400" height="300">
  <figcaption>Plot for all the datasets in testDatasetVehicle.mat.</figcaption>
</pre>

```MATLAB
for locInd = 1:length(xyData{3})
    % Set up for another round of drawing on the figure
    figure(8)
    clf
    hold on
    axis ([0 100 0 100])
    
    % Define a vehicle travel direction vector
    if locInd > 1
        travelVec = xyData{3}(locInd,:) - xyData{3}(locInd-1,:);
    else
        travelVec = xyData{3}(2,:) - xyData{3}(1,:);
    end
    
    % Determine the map points in a circular ROI around the vehicle
    mapIdxROI = rangesearch(xyData{1},xyData{3}(locInd,:),ROIradius);
    % Define counting variables to loop through the ROI indices
    counter = 1;
    totalElems = length(mapIdxROI{:});
    % Loop through the map ROI indices and check if they are in front of
    % the vehicle. If not, discard them and shorten the vector of indices.
    while counter <= totalElems
        % Check the dot product of the travel vector and the vector to the
        % data point from the vehicle
        if 0 > dot(travelVec,xyData{1}(mapIdxROI{:}(counter),:) - xyData{3}(locInd,:))
            % If the dot product is negative, the point is behind the
            % vehicle and can be removed
            mapIdxROI = {[mapIdxROI{:}(1:counter-1) mapIdxROI{:}(counter+1:end)]};
            % compensate for having removed one entry
            totalElems = totalElems - 1;
        else
            % Only increment the counter if no points were removed. If
            % points were removed, the next one will have been shifted into
            % the current vector location indexed by the counter and there
            % is no need to increment.
            counter = counter + 1;
        end
    end
    % Determine the rover points in a circular ROI around the vehicle
    roverIdxROI = rangesearch(xyData{2},xyData{3}(locInd,:),ROIradius);
    % Define counting variables to loop through the ROI indices
    counter = 1;
    totalElems = length(roverIdxROI{:});
    % Loop through the rover ROI indices and check if they are in front of
    % the vehicle. If not, discard them and shorten the vector of indices.
    while counter <= totalElems
        % Check the dot product of the travel vector and the vector to the
        % data point from the vehicle
        if 0 > dot(travelVec,xyData{2}(roverIdxROI{:}(counter),:) - xyData{3}(locInd,:))
            % If the dot product is negative, the point is behind the
            % vehicle and can be removed
            roverIdxROI = {[roverIdxROI{:}(1:counter-1) roverIdxROI{:}(counter+1:end)]};
            % compensate for having removed one entry
            totalElems = totalElems - 1;
        else
            % Only increment the counter if no points were removed. If
            % points were removed, the next one will have been shifted into
            % the current vector location indexed by the counter and there
            % is no need to increment.
            counter = counter + 1;
        end
    end
    
    % Subset the map and rover data to handle only the relevant
    % semicircular ROI
    mapDataROI = xyData{1}(mapIdxROI{:},:);
    roverDataROI = xyData{2}(roverIdxROI{:},:);
    
    % Binary compatibility analysis (mutually nearest neighbor points)
    % First, associate data points in the sets using a nearest neighbor search
    [idx1to2,dist1] = knnsearch(roverDataROI,mapDataROI);
    [idx2to1,dist2] = knnsearch(mapDataROI,roverDataROI);
    
    Nmatch = length(idx1to2);
    
    if Nmatch > 0
        % Find mutual matches between nearest neighbors. These points are "most" in
        % agreement in that they are mutual nearest neighbor matches
        mutual = nan(Nmatch,1);
        % Run through the indices of matches from rover data to the map
        for i = 1:length(idx1to2)
            % If there is a mutual match
            if(idx2to1(idx1to2(i)) == i)
                % Note the match in a result vector
                mutual(i) = 1;
            else
                mutual(i) = 0;
            end
        end
        
        % Determine the binary compatibility of the data sets (percentage of points
        % that are mutually nearest neighbors)
        binMetric = sum(mutual)/length(mutual);
        fprintf("%.2f percent of map features matched in rover data set\n",100*binMetric);
        % Determine the rms error between mutually compatible points
        rmsError = sqrt(mean(dist1(mutual == 1).^2));
        fprintf("RMS error for matched features is %.2f units\n",rmsError);
    else
        fprintf("No matched features in the ROI\n");
        mutual = [];
    end
    
    % Determine the vehicle heading angle from the travel vector
    startAngle = atan2(travelVec(2),travelVec(1));
    % Create a semicircle centered around the vehicle heading angle
    semicrc = ROIradius.*[cos((-pi/2:0.1:pi/2) + startAngle); sin((-pi/2:0.1:pi/2) + startAngle)];
    if Nmatch > 0
        patch(semicrc(1,:) + xyData{3}(locInd,1), semicrc(2,:) + xyData{3}(locInd,2), interp1(linspace(0.5,2,256)',cMap,rmsError,'nearest','extrap'))
    else
        patch(semicrc(1,:) + xyData{3}(locInd,1), semicrc(2,:) + xyData{3}(locInd,2), [0.4 0.4 0.4])    
    end
    for i = 1:length(xyData{1})
        plot(xyData{1}(i,1),xyData{1}(i,2),'bo','Markersize',10,'Markerfacecolor','white');
        %text(xyData{1}(i,1)+2,xyData{1}(i,2),sprintf('%d',i))
    end
    for i = 1:length(xyData{2})
        plot(xyData{2}(i,1),xyData{2}(i,2),'ro','Markersize',10,'Markerfacecolor','white');
        %text(xyData{2}(i,1)+2,xyData{2}(i,2),sprintf('%d',i))
    end
    plot(xyData{3}(locInd,1),xyData{3}(locInd,2),'kd','Markersize',10,'MarkerFaceColor','black');
    for i = 1:size(mapDataROI,1)
        plot(mapDataROI(i,1),mapDataROI(i,2),'bo','Markersize',10,'Markerfacecolor','b');
        %text(xyData{1}(i,1)+2,xyData{1}(i,2),sprintf('%d',i))
    end
    for i = 1:size(roverDataROI,1)
        plot(roverDataROI(i,1),roverDataROI(i,2),'ro','Markersize',10,'Markerfacecolor','r');
        %text(xyData{2}(i,1)+2,xyData{2}(i,2),sprintf('%d',i))
    end
    plot(xyData{3}(locInd,1)+[0 travelVec(1)],xyData{3}(locInd,2)+[0 travelVec(2)],'k-.')
    % Indicate on the plot that these points match
    for i = 1:length(mutual)
        if 1 == mutual(i)
            plot([mapDataROI(idx2to1(idx1to2(i)),1) roverDataROI(idx1to2(i),1)],[mapDataROI(idx2to1(idx1to2(i)),2) roverDataROI(idx1to2(i),2)],'k','linewidth',2)
        end
    end
    
    
    % Find any data points that are missing from the reference (data set 1) in
    % the rover (data set 2)
    missing = zeros(length(roverDataROI),1);
    for i = 1:length(idx1to2)
        pos = find(i == idx2to1);
        if isempty(pos)
            missing(i) = 1;
            plot(mapDataROI(i,1),mapDataROI(i,2),'ko','Markersize',25)
        end
    end
    fprintf("%d features in the rover data set could not be matched to a corresponding map feature\n",sum(missing));
    
    % Find duplicate data points in the rover (data set 2) when compared with
    % the reference (data set 1)
    duplicate = zeros(length(roverDataROI),1);
    for i = 1:length(idx1to2)
        pos = find(i == idx2to1);
        if length(pos) > 1
            % Determine which of the duplicates is farther from the reference
            [~,minIdx] = min(sum((roverDataROI(pos,:)' - mapDataROI(i,:)').^2));
            for j = 1:length(pos)
                if j ~= minIdx
                    duplicate(pos(j)) = 1;
                    plot(roverDataROI(pos(j),1),roverDataROI(pos(j),2),'ks','Markersize',25)
                end
            end
        end
    end
    fprintf("%d features in the rover data set appear to be duplicates\n",sum(duplicate));
    pause(0.3);
 end
```

<pre align="center">
  <img src=".\Images\script_AssociatePointsIncremental_Ex1.jpg" alt="fcn_P2P_pointsFillPointSampleSets picture" width="600" height="300">
  <figcaption>Plotting the biased dataset and pairing the biased datatset with original.</figcaption>
</pre>

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>
***


### Patch Functions

A patch is an object, such as a barrel, stored as a closed outline of points. These functions make patches, plot them, and check whether a vehicle would hit them.

<ul>
	<li>fcn_P2P_patchFillSamplePatches: loads some sample patches to use for testing the other functions</li>
	<li>fcn_P2P_patchFillBarrelAtPoint, fcn_P2P_patchFillConeAtPoint, fcn_P2P_patchFillSquareAtPoint, fcn_P2P_patchFillType3BarricadeAtPoint: make a patch of that shape at a chosen place and orientation</li>
	<li>fcn_P2P_patchFillPatchArrayViaUserInputs: makes a patch from points clicked in a figure with the mouse</li>
	<li>fcn_P2P_patchInsertPoints: adds points to a patch, keeping them in order around its outline</li>
	<li>fcn_P2P_patchDetermineAABB: finds the box, lined up with the X and Y axes, that just holds a patch</li>
	<li>fcn_P2P_patchInferPrimitive: fits a circle and a rectangle to a patch, and keeps the one closer to its outline. If neither is close, the patch is called irregular</li>
	<li>fcn_P2P_patchPlotPatch: plots patches</li>
	<li>fcn_P2P_patchCheckStraightCollisions: checks whether a vehicle on a straight path hits any of the patches, and where; if not, how close it comes</li>
	<li>fcn_P2P_patchCheckCollisions: the same, for a vehicle on a circular path</li>
	<li>fcn_P2P_patchCalcCircularTrajectoryGeometry: the radii that the corners and sides of a turning vehicle follow</li>
	<li>fcn_P2P_patchPlotStraightTrajectory, fcn_P2P_patchPlotCircularTrajectory, fcn_P2P_patchPlotStraightCollisions, fcn_P2P_patchPlotCircularCollisions: plot the paths of a vehicle, and its collisions</li>
	<li>fcn_P2P_conditionalMin: the smallest value among those that satisfy a condition, used by the collision checks</li>
</ul>

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>
***

<!-- USAGE EXAMPLES -->
## Usage
<!-- Use this space to show useful examples of how a project can be used.
Additional screenshots, code examples and demos work well in this space. You may
also link to more resources. -->

1. Open MATLAB and run script_demo_P2P once, from the root of the folder: it puts every folder on the MATLAB path

2. Run any of the various test scripts, such as
   ```sh
   script_test_fcn_P2P_pointsPairXYdata
   ```
   or
   ```sh
   script_test_fcn_P2P_patchCheckCollisions
   ```
_For more examples, please refer to the [Documentation] 

https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation/tree/main/Documents)_

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>
***

<!-- MAKING A RELEASE -->
## Making a release

Other repositories install the latest GitHub release of this one, not its main branch, so a change reaches them only through a release.

1. Run the lab's release check, from the root of the folder, after script_demo_P2P has set the path. It runs the tests of every function (a few minutes), and ends with how many test sections passed:
   ```sh
   fcn_DebugTools_testRepoForRelease('_P2P_')
   ```
   The first demo case of two tests needs a person to click, and skips itself under matlab -batch: script_test_fcn_P2P_pointsFillPointSetViaUserInputs and script_test_fcn_P2P_patchFillPatchArrayViaUserInputs.
2. Move the finished notes from the REVISION HISTORY of script_demo_P2P.m to <a href="#release-notes">Release notes</a>, and leave one line in their place.
3. Commit, and merge into main.
4. On GitHub, choose "Draft a new release". Use the name PointToPointAssociation_ and the date, for example PointToPointAssociation_2026_12_24, as both the tag and the title. Publish it as a full release, not a pre-release: the installer skips those.

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>
***

<!-- RELEASE NOTES -->
## Release notes

### PointToPointAssociation_2026_12_26

New function names, options given by name, a construction-zone demo, and 15 bug fixes. **Code that calls the old names must be changed: see "How to update".**

What's new:

* **Names.** Every function now carries the library's short name, P2P: fcn_Points_pairXYdata is fcn_P2P_pointsPairXYdata, and fcn_Patch_checkCollisions is fcn_P2P_patchCheckCollisions.
* **Options by name.** Optional inputs are given as Name=Value, in any order, for example fcn_P2P_pointsPairXYdata(setA, setB, MaxDistance=2, FigNum=1). Every function that computes something can plot its result with FigNum, and skips its input checks with FigNum=-1.
* **Clear messages.** Wrong inputs stop with a message that says what is wrong.
* **Rectangles.** fcn_P2P_patchInferPrimitive fits a rectangle as well as a circle, and keeps the one closer to the outline. A rectangle is [xCenter yCenter length width angle].
* **Demo 6.** A vehicle drives through a construction zone of 59 barrels, and a map check finds the one that was moved.
* **Tests.** The lab's release check runs every test, and the tests check their answers.

Fixed:

* fcn_P2P_pointsPairXYdata lost the points of one set when the other was empty.
* fcn_P2P_patchInsertPoints often made an outline that crossed itself.
* fcn_P2P_patchCheckCollisions and fcn_P2P_patchCheckStraightCollisions gave wrong times when the vehicle overlaps an object at the start, and wrong clearances in some cases. They stopped with an error when there were no objects, and drew their plots many times over.
* The collision checks no longer stop and wait for a typed time. Without TimeHorizon, the plotted path runs until the last collision or closest approach.
* fcn_P2P_pointsAddRadialNoise returned only the first set when the sets were given as a column.
* fcn_P2P_pointsCheckInputsToFunctions accepted wrong datasets.
* fcn_P2P_conditionalMin stopped with an error for a row of values with a column of flags.

How to update:

1. Change the start of each name, and make the next letter a capital: fcn_Points_ becomes fcn_P2P_points, and fcn_Patch_ becomes fcn_P2P_patch. conditionalMin becomes fcn_P2P_conditionalMin. The main demo is now script_demo_P2P.
2. Give the optional inputs by name:

   | Old optional input | Now |
   |---|---|
   | fig_num (every function) | FigNum=1 |
   | t_f (both collision checks) | TimeHorizon=5 |
   | maxDist (pointsPairXYdata) | MaxDistance=2 |
   | flag_noise_type (pointsAddRadialNoise) | NoiseType=2 |
   | filename (pointsFillPointSampleSets, patchFillSamplePatches) | FileName='myFile.mat' |
   | indices (patchPlotPatch, patchDetermineAABB, patchInferPrimitive) | Indices=[1 3] |
   | flag_show_points (patchPlotPatch) | ShowPoints=true |

What may break:

* The old names are gone; nothing forwards them to the new ones.
* The flags, times and clearances of fcn_P2P_patchCheckStraightCollisions are now columns, as its header says. They were rows.
* fcn_P2P_patchPlotCircularCollisions no longer takes a time, which it never used.
* Some patches that were called circular are now rectangular (a square, a cone's base) or irregular (a triangle).
* fcn_P2P_pointsCheckInputsToFunctions refuses types it does not know.
* The environment flags are now MATLABFLAG_P2P_FLAG_CHECK_INPUTS and MATLABFLAG_P2P_FLAG_DO_DEBUG.

### PointToPointAssociation_2026_12_25

A demo menu, the current lab installer, and repairs.

What's new:

* script_demo_PointToPointAssociation opens a menu of five demos, each with an explanation file in Documents. The examples that were in that script are now these demos. The one that needs mouse clicks is in script_test_fcn_Points_fillPointSetViaUserInputs.
* The libraries are listed in dependencies.json, and the latest release of each is installed. GeometryClass, which the circular collision check needs, is now included.

Fixed:

* fcn_Points_plotLaneMarkers, fcn_Points_plotTrajectoryFromPath, and the 'traversals' check of fcn_Points_checkInputsToFunctions work with the 2026 releases of PathClass.
* fcn_Patch_inferPrimitive runs again. It finds circles; a long, thin patch stays irregular. Rectangles are not written yet.
* The second output of fcn_Patch_plotPatch, the handles of the points, can be used again. The points are hidden, unless the new optional fourth input, flag_show_points, is 1.
* fcn_Patch_plotStraightCollisions and fcn_Patch_plotCircularCollisions work when the flags or the objects are given as a column.
* fcn_Patch_checkCollisions and fcn_Patch_checkStraightCollisions give a clear message when the rear distance or the width is empty.
* Four expected answers in script_test_fcn_Patch_checkStraightCollisions were wrong; the function was right. The headers of nine functions are corrected.

What may break:

* The test data moved from the Functions folder to the Data folder. Code that loads testDatasetVehicle.mat from this library needs its Data folder on the path.
* script_AssociatePointsIncremental moved to the new Archive folder, which is not on the MATLAB path.

### PointToPointAssociation_2026_12_24

The first release. It fixed three functions:

* fcn_Points_pairXYdata no longer stops with an error when the second set has more points than the first.
* fcn_Patch_plotCircularTrajectory runs again; before, asking fcn_Patch_checkCollisions for a plot always stopped with an error.
* fcn_Points_plotSetsXY(datasets, []) opens a new figure instead of stopping with an error.

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>
***

<!-- LICENSE -->
## License

Distributed under the MIT License. See `LICENSE` for more information.

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>
***

<!-- CONTACT -->
## Contact

Prof. Sean Brennan - sbrennan@psu.edu

Project Link: [FeatureExtraction_Association_PointToPointAssociation](https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation)

<a href="#featureextraction_association_pointtopointassociation">Back to top</a>
***

<!-- MARKDOWN LINKS & IMAGES -->
<!-- https://www.markdownguide.org/basic-syntax/#reference-style-links -->
[contributors-shield]: https://img.shields.io/github/contributors/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation.svg?style=for-the-badge
[contributors-url]: https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation/graphs/contributors
[forks-shield]: https://img.shields.io/github/forks/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation.svg?style=for-the-badge
[forks-url]: https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation/network/members
[stars-shield]: https://img.shields.io/github/stars/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation.svg?style=for-the-badge
[stars-url]: https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation/stargazers
[issues-shield]: https://img.shields.io/github/issues/ivsg-psu/reFeatureExtraction_Association_PointToPointAssociationpo.svg?style=for-the-badge
[issues-url]: https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation/issues
[license-shield]: https://img.shields.io/github/license/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation.svg?style=for-the-badge
[license-url]: https://github.com/ivsg-psu/FeatureExtraction_Association_PointToPointAssociation/blob/master/LICENSE.txt

