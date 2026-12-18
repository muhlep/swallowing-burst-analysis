function outputDir = burst_beta_power_timing(betaFiles, eventFile, outputRoot, runReference)
% Marker-aligned beta power and event onsets on matched ROI-trial support.
% The Gaussian reference preserves the empirical mean and covariance within
% each participant and ROI in expectation. Its contrasts are exploratory.

if nargin < 4
    runReference = true;
end
assert(isfolder(outputRoot), 'Output root missing: %s', outputRoot);
assert(isfile(eventFile), 'Event file missing: %s', eventFile);
seed = 20261202;
previousRng = rng;
restoreRng = onCleanup(@() rng(previousRng)); %#ok<NASGU>
rng(seed, 'twister');

fs = 600;
nSamples = 600;
nROIs = 21;
widths = [0.3 0.4];
sampleOffset = (0:nSamples-1)' - round(0.4*fs);
widthSamples = round(widths*fs);
pre = sampleOffset >= -widthSamples & sampleOffset < 0;
post = sampleOffset >= 0 & sampleOffset < widthSamples;
conditions = ["EMG2"; "EMG3"];
binSize = 15; % 25 ms
nBins = 480/binSize; % Restrict the profile to [-0.4, +0.4).
nBootstrap = 20000;
drawsPerBatch = 1024;
nBatches = 2;

paths = sort(string(betaFiles(:)));
assert(~isempty(paths) && all(isfile(paths)), 'Beta ROI input files are missing.');
S = load(eventFile, 'BurstMirrorPadded');
B = S.BurstMirrorPadded;
I = B.CorticalInventory;
I = I(strcmpi(string(I.Band), "beta") & I.ZThreshold==2 & logical(I.TrialValid), ...
    {'Subject','Condition','Signal','OriginalTrial','MinimumDurationSamples'});
E = B.CorticalEvents;
E = E(strcmpi(string(E.Band), "beta") & E.ZThreshold==2 & ...
    string(E.Condition)=="EMG2" & logical(E.PrimaryEligible), ...
    {'Subject','Signal','OriginalTrial','OnsetSample'});
N = B.CorticalNormalization;
N = N(strcmpi(string(N.Band), "beta"), {'Subject','Signal','NormCenter','NormScale'});
pad = B.cfg.mirrorPadSamples;
clear B S
subjects = unique(string(I.Subject));
n = numel(subjects);
minSamples = unique(I.MinimumDurationSamples);
assert(n==numel(paths) && isequal(minSamples, ceil(2*fs/mean([13 30]))) && pad==599, ...
    'Unexpected cohort, minimum duration, or padding.');
assert(isequal(unique(string(I.Condition)), conditions), ...
    'Unexpected conditions in the final beta inventory.');
assert(height(N)==n*nROIs, 'Unexpected number of beta normalization rows.');
assert(all(sum(pre,1)==widthSamples) && all(sum(post,1)==widthSamples), ...
    'Unequal time support for paired halves.');

studyPower = nan(n,1);
eventPre = nan(n,numel(widths));
eventPost = eventPre;
powerPre = eventPre;
powerPost = eventPre;
observedPower = nan(n,nBins);
observedOnsets = observedPower;
trialCounts = zeros(n,2);
pathBySubject = strings(n,1);
binSamples = reshape(1:nBins*binSize, binSize, nBins);
binStart = reshape(sampleOffset(binSamples(1,:)),[],1)/fs;
binEnd = binStart + binSize/fs;

fprintf('\nA | OBSERVED BETA POWER AND ONSETS\n');
for k = 1:numel(paths)
    R = readBetaROI(paths(k), conditions, nROIs, nSamples, fs);
    s = find(subjects==string(R.subject));
    assert(isscalar(s) && strlength(pathBySubject(s))==0, ...
        'Missing or repeated ROI participant at file %d.', k);
    pathBySubject(s) = paths(k);
    [savedOnsets, counts] = matchInventory(R, I, E, conditions, nSamples, minSamples);
    trialCounts(s,:) = counts;
    regionPower = zeros(nROIs,nSamples);
    regionOnsets = zeros(nROIs,nBins);
    regionProfiles = zeros(nROIs,2*numel(widths));
    regionPrevalence = regionProfiles;
    fullLogRatio = zeros(nROIs,1);
    for r = 1:nROIs
        x = roiTrials(R,1,r);
        ref = roiTrials(R,2,r);
        referencePower = mean(ref.^2,'all');
        swPower = mean(x.^2,1);
        assert(isfinite(referencePower) && referencePower>0 && all(isfinite(swPower)), ...
            'Invalid power at file %d, ROI %d.', k, r);
        power = swPower/referencePower;
        fullLogRatio(r) = log(mean(swPower))-log(referencePower);
        regionPower(r,:) = 100*power;
        regionProfiles(r,:) = 100*[mean(power(pre(:,1))) mean(power(pre(:,2))) ...
            mean(power(post(:,1))) mean(power(post(:,2)))];
        [regionPrevalence(r,:),regionOnsets(r,:)] = onsetPrevalence( ...
            savedOnsets{r}, pre, post, binSize, nBins);
    end
    studyPower(s) = median(fullLogRatio);
    observedPower(s,:) = mean(reshape(mean(regionPower(:,1:nBins*binSize),1), ...
        binSize,nBins),1);
    observedOnsets(s,:) = mean(regionOnsets,1);
    powerPre(s,:) = mean(regionProfiles(:,1:2),1);
    powerPost(s,:) = mean(regionProfiles(:,3:4),1);
    eventPre(s,:) = mean(regionPrevalence(:,1:2),1);
    eventPost(s,:) = mean(regionPrevalence(:,3:4),1);
    fprintf('  [%d/%d] %d swallowing and %d reference trials\n', k, n, counts);
end
assert(all(strlength(pathBySubject)>0), 'Incomplete participant coverage.');
wholeEpochPowerPercent = 100*expm1(mean(studyPower));

[~, suffix] = fileparts(tempname(outputRoot));
outputDir = fullfile(outputRoot, ['SWALLOWING_BETA_POWER_ONSETS_' suffix]);
[ok,message] = mkdir(outputDir);
assert(ok, 'Could not create output folder: %s', message);
indices = randi(n,n,nBootstrap);
HalfWidthSec = widths(:);
NParticipants = repmat(n,numel(widths),1);
PowerPrePercentOfReference = mean(powerPre,1)';
PowerPostPercentOfReference = mean(powerPost,1)';
[PowerDifferencePP,PowerCI95Lower,PowerCI95Upper] = ...
    summarize(powerPost-powerPre,indices);
OnsetPrePercent = mean(eventPre,1)';
OnsetPostPercent = mean(eventPost,1)';
[OnsetDifferencePP,OnsetCI95Lower,OnsetCI95Upper] = ...
    summarize(eventPost-eventPre,indices);
SamplesPerHalf = widthSamples(:);
Observed = table(HalfWidthSec,NParticipants,SamplesPerHalf,PowerPrePercentOfReference, ...
    PowerPostPercentOfReference,PowerDifferencePP,PowerCI95Lower,PowerCI95Upper, ...
    OnsetPrePercent,OnsetPostPercent,OnsetDifferencePP,OnsetCI95Lower,OnsetCI95Upper);
Profile = table(binStart,binEnd,mean(observedPower,1)',mean(observedOnsets,1)', ...
    'VariableNames',{'BinStartSec','BinEndSec','MeanPowerPercentOfReference', ...
    'ROITrialsWithOnsetPercent'});
QC = table(n,nROIs,fs,nSamples,sum(trialCounts(:,1)),sum(trialCounts(:,2)), ...
    height(I),minSamples,pad,wholeEpochPowerPercent,true,seed,nBootstrap, ...
    'VariableNames',{'NParticipants','NROIs','SamplingRateHz','NSamples', ...
    'NSwallowTrials','NReferenceTrials','NMatchedROITrials','MinimumDurationSamples', ...
    'MirrorPadSamples','WholeEpochPowerChangePercent', ...
    'ExactROITrialKeys','Seed','NBootstrap'});
writetable(Observed,fullfile(outputDir,'OBSERVED_WINDOWS.csv'));
writetable(Profile,fullfile(outputDir,'OBSERVED_25MS_PROFILE.csv'));
writetable(QC,fullfile(outputDir,'OBSERVED_QC.csv'));
disp(QC);
disp(Observed);
fprintf('\nA COMPLETE\n%s\n',outputDir);
if ~runReference
    return
end

fprintf('\nB | GAUSSIAN REFERENCE FITTED WITHIN PARTICIPANT AND ROI\n');
modelHalf = nan(n,4,nBatches);
modelProfile = nan(n,nBins,nBatches);
modelPower = nan(n,nBins,nBatches);
momentError = nan(n,1);
observedLag = nan(n,1);
modelLag = nan(n,1);
lag = round(0.05*fs);
for s = 1:n
    R = readBetaROI(pathBySubject(s), conditions, nROIs, nSamples, fs);
    [savedOnsets,~] = matchInventory(R,I,E,conditions,nSamples,minSamples);
    labels = string(R.roiLabels(:));
    subjectNorm = N(string(N.Subject)==subjects(s),:);
    [found, normRow] = ismember(labels,string(subjectNorm.Signal));
    assert(height(subjectNorm)==nROIs && all(found) && numel(unique(normRow))==nROIs, ...
        'Normalization rows do not match ROIs at participant %d.', s);
    sumHalf = zeros(4,nBatches);
    sumProfile = zeros(nBins,nBatches);
    sumPower = zeros(nBins,nBatches);
    err = zeros(nROIs,1);
    empLag = zeros(nROIs,1);
    fitLag = empLag;
    for r = 1:nROIs
        x = roiTrials(R,1,r);
        refPower = mean(roiTrials(R,2,r).^2,'all');
        analytic = mirrorAnalytic(x,pad);
        center = subjectNorm.NormCenter(normRow(r));
        scale = subjectNorm.NormScale(normRow(r));
        assert(isfinite(center) && isfinite(scale) && scale>0, ...
            'Invalid event-table normalization at participant %d, ROI %d.', s,r);
        recovered = detectableOnsets(analytic,center,scale,minSamples);
        assert(isequal(recovered,savedOnsets{r}), ...
            'Detector did not reproduce saved onsets at participant %d, ROI %d.',s,r);
        mu = mean(analytic,1);
        basis = (analytic-mu)/sqrt(size(analytic,1));
        % Real random weights preserve the real-signal covariance, and the
        % linear mirror-Hilbert operation commutes with the trial mixture.
        target = mean(x.^2,1);
        sampled = zeros(1,nSamples);
        obsProduct = mean(x(:,1:end-lag).*x(:,1+lag:end),'all');
        refProduct = 0;
        for b = 1:nBatches
            z = randn(drawsPerBatch,size(x,1))*basis + mu;
            realZ = real(z);
            batchPower = mean(realZ.^2,1);
            sampled = sampled+batchPower/nBatches;
            refProduct = refProduct+ ...
                mean(realZ(:,1:end-lag).*realZ(:,1+lag:end),'all')/nBatches;
            [half,profile] = onsetPrevalence( ...
                detectableOnsets(z,center,scale,minSamples),pre,post,binSize,nBins);
            sumHalf(:,b) = sumHalf(:,b) + half';
            sumProfile(:,b) = sumProfile(:,b) + profile';
            binnedPower = mean(reshape(batchPower(1:nBins*binSize),binSize,nBins),1);
            sumPower(:,b) = sumPower(:,b) + (100*binnedPower/refPower)';
        end
        err(r) = sqrt(mean((sampled-target).^2))/mean(target);
        empLag(r) = obsProduct/mean(target);
        fitLag(r) = refProduct/mean(sampled);
    end
    modelHalf(s,:,:) = reshape(sumHalf/nROIs,1,4,nBatches);
    modelProfile(s,:,:) = reshape(sumProfile/nROIs,1,nBins,nBatches);
    modelPower(s,:,:) = reshape(sumPower/nROIs,1,nBins,nBatches);
    momentError(s) = mean(err);
    observedLag(s) = mean(empLag);
    modelLag(s) = mean(fitLag);
    fprintf('  [%d/%d] model and detector check complete\n',s,n);
end

expectedPre = mean(modelHalf(:,1:2,:),3);
expectedPost = mean(modelHalf(:,3:4,:),3);
ReferencePrePercent = mean(expectedPre,1)';
ReferencePostPercent = mean(expectedPost,1)';
ReferenceDifferencePP = mean(expectedPost-expectedPre,1)';
[ObservedMinusReferencePP,ConditionalBootstrapCI95Lower, ...
    ConditionalBootstrapCI95Upper] = summarize( ...
    (eventPost-eventPre)-(expectedPost-expectedPre),indices);
batchD = squeeze(mean(modelHalf(:,3:4,:)-modelHalf(:,1:2,:),1));
BetweenBatchAbsDifferencePP = abs(batchD(:,1)-batchD(:,2));
ObservedSumOfHalfPrevalencesPercent = mean(eventPre+eventPost,1)';
ReferenceSumOfHalfPrevalencesPercent = mean(expectedPre+expectedPost,1)';
ModelComparison = table(HalfWidthSec,NParticipants,OnsetPrePercent,OnsetPostPercent, ...
    OnsetDifferencePP,ReferencePrePercent,ReferencePostPercent,ReferenceDifferencePP, ...
    ObservedMinusReferencePP,ConditionalBootstrapCI95Lower,ConditionalBootstrapCI95Upper, ...
    ObservedSumOfHalfPrevalencesPercent,ReferenceSumOfHalfPrevalencesPercent, ...
    BetweenBatchAbsDifferencePP);
ModelProfile = [Profile table(mean(mean(modelPower,3),1)', ...
    mean(mean(modelProfile,3),1)', 'VariableNames', ...
    {'ReferencePowerPercentOfEMG3','ReferenceROITrialsWithOnsetPercent'})];
ModelQC = table(n,n*nROIs,drawsPerBatch*nBatches,seed,true, ...
    mean(momentError),max(momentError),mean(observedLag),mean(modelLag), ...
    'VariableNames',{'NParticipants','NParticipantROIs','SimulatedTrialsPerROI', ...
    'Seed','ExactObservedDetectorReproduction','MeanPowerProfileRelativeRMSE', ...
    'MaxParticipantMeanPowerProfileRelativeRMSE','ObservedLag50MsProductOverPower', ...
    'ReferenceLag50MsProductOverPower'});
writetable(ModelComparison,fullfile(outputDir,'REFERENCE_WINDOWS.csv'));
writetable(ModelProfile,fullfile(outputDir,'REFERENCE_25MS_PROFILE.csv'));
writetable(ModelQC,fullfile(outputDir,'REFERENCE_QC.csv'));
disp(ModelQC);
disp(ModelComparison);
fprintf('\nB COMPLETE\n%s\n',outputDir);
end

function R = readBetaROI(path,conditions,nROIs,nSamples,fs)
F = load(path,'ROIPilot');
R = F.ROIPilot;
assert(strcmpi(string(R.bandLabel),"beta") && ...
    isequal(double(R.band(:))',[13 30]), 'Unexpected ROI frequency band.');
assert(isequal(string(R.conditions(:)),conditions), 'Expected EMG2 and EMG3.');
labels = string(R.roiLabels(:));
assert(numel(labels)==nROIs && numel(unique(labels))==nROIs && ...
    all(~ismissing(labels)) && all(strlength(labels)>0), 'Invalid ROI labels.');
for c = 1:numel(conditions)
    x = R.roiData{c};
    t = double(R.time{c}(:));
    assert(size(x,1)==nROIs && size(x,2)>1 && size(x,3)==nSamples && ...
        isreal(x) && all(isfinite(x),'all'), 'Invalid ROI array in condition %d.', c);
    assert(numel(t)==nSamples && all(abs(diff(t)-1/fs)<1e-8), ...
        'Unexpected sampling grid in condition %d.', c);
    if c==1
        assert(max(abs(t-(-0.4+(0:nSamples-1)'/fs)))<1e-8, ...
            'The saved swallowing time axis does not match the final EMG2 onset grid.');
    end
end
end

function [S,counts] = matchInventory(R,I,E,conditions,nSamples,minSamples)
labels = string(R.roiLabels(:));
S = cell(numel(labels),1);
counts = zeros(1,numel(conditions));
I = I(string(I.Subject)==string(R.subject),:);
E = E(string(E.Subject)==string(R.subject),:);
sourceConditions = string(R.trialInventory.Condition);
for c = 1:numel(conditions)
    trials = double(R.trialInventory.OriginalTrial(sourceConditions==conditions(c)));
    nTrials = size(R.roiData{c},2);
    assert(numel(trials)==nTrials && all(isfinite(trials)) && ...
        numel(unique(trials))==nTrials, 'Invalid original trial keys.');
    counts(c) = nTrials;
    q = string(I.Condition)==conditions(c);
    actual = string(I.Signal(q))+"|"+string(I.OriginalTrial(q));
    expected = repelem(labels,nTrials,1)+"|"+repmat(string(trials(:)),numel(labels),1);
    assert(isequal(sort(actual(:)),sort(expected(:))), ...
        'ROI-trial support does not match the final event-table inventory.');
    if c==1
        [validROI,roiIndex] = ismember(string(E.Signal),labels);
        [validTrial,trialIndex] = ismember(double(E.OriginalTrial),trials);
        samples = double(E.OnsetSample);
        assert(all(validROI & validTrial & samples==fix(samples) & ...
            samples>=1 & samples<=nSamples-minSamples+1), 'Invalid saved event-table onset.');
        for r = 1:numel(labels)
            q = roiIndex==r;
            S{r} = sparse(trialIndex(q),samples(q),ones(sum(q),1),nTrials,nSamples)>0;
            assert(nnz(S{r})==sum(q), 'Duplicate event-table onset in ROI and trial.');
        end
    end
end
end

function x = roiTrials(R,c,r)
x = reshape(double(R.roiData{c}(r,:,:)),size(R.roiData{c},2),[]);
end

function z = mirrorAnalytic(x,pad)
n = size(x,2);
padded = [fliplr(x(:,1:pad)) x fliplr(x(:,end-pad+1:end))];
lengthFFT = size(padded,2);
h = zeros(1,lengthFFT);
h(1) = 1;
h(2:floor((lengthFFT+1)/2)) = 2;
if mod(lengthFFT,2)==0
    h(lengthFFT/2+1) = 1;
end
z = ifft(fft(padded,[],2).*h,[],2);
z = z(:,pad+(1:n));
end

function onset = detectableOnsets(analytic,center,scale,minSamples)
z = (abs(analytic)-center)/scale;
above = z>=2;
[nTrials,nSamples] = size(above);
[starts,trial] = find((above & ~[false(nTrials,1) above(:,1:end-1)])');
stops = find((above & ~[above(:,2:end) false(nTrials,1)])');
stops = mod(stops-1,nSamples)+1;
first = sub2ind(size(above),trial,starts);
leftParent = cumprod(z>=1.5,2)>0;
keep = stops-starts+1>=minSamples & ~leftParent(first);
onset = sparse(trial(keep),starts(keep),ones(sum(keep),1),nTrials,nSamples)>0;
end

function [halves,profile] = onsetPrevalence(onset,pre,post,binSize,nBins)
nTrials = size(onset,1);
halves = zeros(1,2*size(pre,2));
for w = 1:size(pre,2)
    halves(w) = 100*nnz(any(onset(:,pre(:,w)),2))/nTrials;
    halves(size(pre,2)+w) = 100*nnz(any(onset(:,post(:,w)),2))/nTrials;
end
if nargout>1
    [trial,sample] = find(onset(:,1:nBins*binSize));
    bin = ceil(sample/binSize);
    hasOnset = sparse(trial,bin,ones(numel(trial),1),nTrials,nBins)>0;
    profile = 100*full(sum(hasOnset,1))/nTrials;
end
end

function [estimate,lower,upper] = summarize(values,indices)
estimate = mean(values,1)';
lower = zeros(size(estimate));
upper = lower;
nBootstrap = size(indices,2);
for j = 1:numel(estimate)
    x = values(:,j);
    means = sort(mean(x(indices),1));
    ci = interp1(1:nBootstrap,means,1+(nBootstrap-1)*[0.025 0.975],'linear');
    lower(j) = ci(1);
    upper(j) = ci(2);
end
end
