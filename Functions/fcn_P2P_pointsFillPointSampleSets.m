function datasets_array = fcn_P2P_pointsFillPointSampleSets(options)
% fcn_P2P_pointsFillPointSampleSets
% Produces pre-defined sample datasets or loads an existing dataset from a
% file.
%
% FORMAT:
%
%       datasets_array = fcn_P2P_pointsFillPointSampleSets((FileName=fileName), ...
%           (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs, in any order.
%
% INPUTS:
%
%      (none required)
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FileName: the name of a .mat file to load the data sets from. Default
%      is '': the built-in sets.
%
%      FigNum: a figure number to plot the data sets, each starting with the
%      word Start. Default is []: no plot. If set to -1, skips any input
%      checking or debugging, and plots nothing.
%
% OUTPUTS:
%
%      datasets_array: an cell array of datasets
%
% DEPENDENCIES:
%
%      (none outside base MATLAB)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_P2P_pointsFillPointSampleSets
%       for a full test suite.
%
% This function was adapted on 2022_01_12 by C. Beal from S. Brennan's
% script_test_fcn_Paths_fillSamplePaths
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2020_01_12
% - adapted for XY datasets without path ordering
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Renamed from fcn_Points_fillPointSampleSets, and brought to the form of the
%   IVSG template: optional inputs are given as Name=Value pairs, inputs
%   are checked with their own messages, and FigNum=-1 skips the checks

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


% Declare the inputs. This block only names the inputs and sets the
% option defaults: it has no class, size, or validator checks, so it
% adds little time to each call. The real input checks are in the
% gated section below, which can be skipped with FigNum=-1 or with
% the MATLABFLAG_P2P_FLAG_CHECK_INPUTS environment variable.
arguments
    options.FileName = ''
    options.FigNum = []
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the FigNum option is given
% a value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(options.FigNum,-1)
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 1; % Flag to perform input checking
    MATLABFLAG_P2P_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_P2P_FLAG_CHECK_INPUTS");
    MATLABFLAG_P2P_FLAG_DO_DEBUG = getenv("MATLABFLAG_P2P_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_P2P_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_P2P_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_P2P_FLAG_DO_DEBUG);
        flag_check_inputs  = str2double(MATLABFLAG_P2P_FLAG_CHECK_INPUTS);
    end
end

% flag_do_debug = 1;

if flag_do_debug % If debugging is on, print on entry/exit to the function
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%    _____                   _
%   |_   _|                 | |
%     | |  _ __  _ __  _   _| |_ ___
%     | | | '_ \| '_ \| | | | __/ __|
%    _| |_| | | | |_) | |_| | |_\__ \
%   |_____|_| |_| .__/ \__,_|\__|___/
%               | |
%               |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if 0==flag_max_speed && flag_check_inputs
    if ~(ischar(options.FileName) || isstring(options.FileName))
        error('P2P:pointsFillPointSampleSets:badOption','The FileName option must be the name of a file.');
    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is no plots
if (0==flag_max_speed) && ~isempty(options.FigNum)
    figNum = options.FigNum;
    flag_do_plots = 1;
end

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%    __  __       _
%   |  \/  |     (_)
%   | \  / | __ _ _ _ __
%   | |\/| |/ _` | | '_ \
%   | |  | | (_| | | | | |
%   |_|  |_|\__,_|_|_| |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Main
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if strlength(options.FileName) > 0
    % The user has provided a file name
    if ~isfile(options.FileName) && ~exist(options.FileName,'file')
        error('P2P:pointsFillPointSampleSets:noFile','No file exists at the specified location');
    end
    loadedData = load(options.FileName);
    loadedNames = fieldnames(loadedData);
    if numel(loadedNames) ~= 1
        error('P2P:pointsFillPointSampleSets:badFile','Specified file is not formatted for loading an array of points: it must hold one variable.');
    end
    datasets_array = loadedData.(loadedNames{1});
else
    datasets_array{1} = [
        5.93317972350230,88.8321167883212;
        10.5414746543779,91.7518248175182;
        8.00691244239631,85.0364963503650;
        11.9239631336406,86.7883211678832;
        9.61981566820277,80.6569343065693;
        14.4585253456221,82.1167883211679;
        11.6935483870968,75.4014598540146;
        16.5322580645161,76.8613138686131;
        14.2281105990783,70.4379562043796;
        18.8364055299539,73.0656934306569;
        16.7626728110599,65.4744525547445;
        21.6013824884793,68.1021897810219;
        19.0668202764977,61.3868613138686;
        24.5967741935484,63.7226277372263;
        21.6013824884793,57.2992700729927;
        26.9009216589862,59.0510948905109;
        25.0576036866360,52.9197080291971;
        29.4354838709677,56.1313868613139;
        28.0529953917051,50.0000000000000;
        32.4308755760369,53.5036496350365;
        31.7396313364055,47.6642335766423;
        36.1175115207373,51.7518248175182;
        34.9654377880184,46.7883211678832;
        39.3433179723502,51.1678832116788;
        39.5737327188940,46.2043795620438;
        43.2603686635945,51.4598540145985;
        44.1820276497696,46.7883211678832;
        47.4078341013825,52.9197080291971;
        49.0207373271889,47.9562043795620;
        50.4032258064516,54.9635036496350;
        52.9377880184332,50.2919708029197;
        53.1682027649770,57.8832116788321;
        55.7027649769585,52.6277372262774;
        55.7027649769585,60.8029197080292;
        58.9285714285714,55.8394160583942;
        58.9285714285714,63.4306569343066;
        62.1543778801843,57.8832116788321;
        62.6152073732719,64.8905109489051;
        65.3801843317972,58.4671532846715;
        66.9930875576037,64.5985401459854;
        68.3755760368664,57.2992700729927;
        72.0622119815668,62.2627737226277;
        72.0622119815668,55.2554744525547;
        77.3617511520737,60.5109489051095;
        75.9792626728111,52.0437956204380;
        80.3571428571429,56.7153284671533;
        79.8963133640553,49.1240875912409;
        84.0437788018433,54.3795620437956;
        83.3525345622120,48.2481751824817;
        88.4216589861751,52.6277372262774;
        87.0391705069124,45.9124087591241;
        91.6474654377880,50.0000000000000;
        91.4170506912442,44.7445255474453;
        95.5645161290323,48.2481751824817;
        95.1036866359447,42.9927007299270;
        98.3294930875576,43.2846715328467];

    datasets_array{2} = [
        6.51881720430108,88.6921965317919;
        10.3718637992832,90.8598265895954;
        8.40053763440860,85.0794797687861;
        11.6263440860215,86.2355491329480;
        10.1030465949821,81.0332369942196;
        13.9560931899642,81.6112716763006;
        16.0170250896057,76.9869942196532;
        12.2535842293907,75.5419075144509;
        14.6729390681004,71.2066473988439;
        18.4363799283154,72.5072254335260;
        17.1818996415771,66.2933526011560;
        21.3037634408602,67.1604046242775;
        19.6908602150538,61.9580924855491;
        21.9310035842294,57.9118497109826;
        26.3216845878136,58.4898843930636;
        25.2464157706093,54.0101156069364;
        29.0098566308244,55.5997109826590;
        31.6980286738351,53.1430635838150;
        28.6514336917563,49.8193641618497;
        31.1603942652330,48.5187861271676;
        34.5654121863799,47.3627167630058;
        35.8198924731183,50.9754335260115;
        38.4184587813620,47.0736994219653;
        39.2249103942652,49.9638728323699;
        42.3611111111111,46.9291907514451;
        43.1675627240143,50.1083815028902;
        47.1102150537634,51.4089595375722;
        48.8127240143369,49.3858381502890;
        49.9775985663082,53.8656069364162;
        52.3073476702509,50.8309248554913;
        52.9345878136201,57.0447976878613;
        55.1747311827957,52.5650289017341;
        55.6227598566308,59.9349710982659;
        58.2213261648746,56.4667630057803;
        58.6693548387097,62.6806358381503;
        61.5367383512545,57.7673410404624;
        62.4327956989247,63.8367052023121;
        64.6729390681004,58.6343930635838;
        67.0922939068100,63.2586705202312;
        67.5403225806452,58.2008670520231;
        71.4829749103943,61.0910404624277;
        71.8413978494624,55.7442196531792;
        75.2464157706093,52.9985549132948;
        76.6801075268817,59.9349710982659;
        79.9059139784946,56.0332369942196;
        79.4578853046595,50.2528901734104;
        82.6836917562724,48.5187861271676;
        83.6693548387097,53.2875722543352;
        87.8808243727599,51.8424855491329;
        86.6263440860215,46.0621387283237;
        90.8378136200717,44.6170520231214;
        91.1066308243728,49.5303468208092;
        95.0492831541219,47.6517341040462;
        94.6012544802867,43.3164739884393;
        98.5439068100358,44.4725433526011;
        99.1711469534050,48.3742774566474];

    datasets_array{3} = [
        7.41487455197133,91.4812138728324;
        9.56541218637993,86.9580924855491;
        11.4471326164875,82.9118497109826;
        13.1496415770609,78.8656069364162;
        15.0313620071685,74.3858381502890;
        16.7338709677419,70.7731213872832;
        18.7051971326165,67.5939306358381;
        20.7661290322581,64.7037572254335;
        22.2894265232975,62.1026011560694;
        24.0815412186380,58.7789017341040;
        25.6944444444444,56.0332369942196;
        27.8449820788530,54.0101156069364;
        29.7267025089606,52.1315028901734;
        31.4292114695341,50.5419075144509;
        33.4901433691756,49.8193641618497;
        35.3718637992832,49.2413294797688;
        36.8951612903226,48.9523121387283;
        38.1496415770609,48.5187861271676;
        39.9417562724014,48.5187861271676;
        41.1962365591398,48.5187861271676;
        42.8987455197133,48.5187861271676;
        44.6012544802867,49.2413294797688;
        46.3933691756272,49.9638728323699;
        48.2750896057348,50.9754335260115;
        50.3360215053764,51.9869942196532;
        51.9489247311828,53.2875722543352;
        53.7410394265233,54.7326589595376;
        55.2643369175627,55.8887283236994;
        56.6084229390681,57.3338150289017;
        59.2965949820789,59.7904624277457;
        60.4614695340502,60.0794797687861;
        61.8951612903226,60.5130057803468;
        65.1209677419355,60.9465317919075;
        66.5546594982079,60.8020231213873;
        68.4363799283154,60.2239884393063;
        70.2284946236559,59.5014450867052;
        72.4686379928316,58.0563583815029;
        74.2607526881721,57.9118497109826;
        75.8736559139785,57.0447976878613;
        77.3073476702509,56.0332369942196;
        78.9202508960574,54.2991329479769;
        80.4435483870968,52.9985549132948;
        81.7876344086021,51.6979768786127;
        83.7589605734767,50.6864161849711;
        86.0887096774194,49.5303468208092;
        88.1496415770609,48.3742774566474;
        90.3897849462366,47.7962427745665;
        92.7195340501792,46.6401734104046;
        94.8700716845878,46.0621387283237;
        97.3790322580645,45.9176300578035;
        99.4399641577061,46.2066473988439];
end

%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%    _____       _
%   |  __ \     | |
%   | |  | | ___| |__  _   _  __ _
%   | |  | |/ _ \ '_ \| | | |/ _` |
%   | |__| |  __/ |_) | |_| | (_| |
%   |_____/ \___|_.__/ \__,_|\__, |
%                             __/ |
%                            |___/
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Debug
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if flag_do_plots
    figHandle = figure(figNum);
    axesHandle = get(figHandle,'CurrentAxes');
    if isempty(axesHandle)
        axesHandle = axes('Parent',figHandle);
    end
    flag_was_held = ishold(axesHandle);
    hold(axesHandle,'on');
    for ith_set = 1:numel(datasets_array)
        plot(axesHandle, datasets_array{ith_set}(:,1), datasets_array{ith_set}(:,2), '.', 'MarkerSize', 20);
        text(axesHandle, datasets_array{ith_set}(1,1), datasets_array{ith_set}(1,2), 'Start');
    end
    if ~flag_was_held
        hold(axesHandle,'off');
    end
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%    ______                _   _
%   |  ____|              | | (_)
%   | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%   |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%   | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%   |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% (none)
