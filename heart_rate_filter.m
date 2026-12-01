%% heart_rate_filter.m
% Filters a raw recording, detects beats, tests each window for reliability, and logs only reliable heart rates.
% Input : CSV with columns Time_seconds, Voltage_V (start time in file name as _YYYYMMDD_HHMMSS)
% Output: results table, hrLog.csv (appended), diagnostic plots

clear; clc; close all;

%% ---------------- Settings ----------------
settings.input       = 'Heart_Rate_Data_20261124_153212.csv';
settings.output      = 'hrLog.csv';

settings.resampleHz  = 50;        % Looking at the csv file, the Hz seemed to be ~48 or so. I went up to 50 to be safe and also to get a clean 20 ms step size.
settings.minBPM      = 40;        % Heartrates below 40 are very rare so readings below 40 are likely noise.
settings.maxBPM      = 200;       % Heartrates above 200 are very rare so readings above 200 are likely noise.
settings.band        = [0.5 5];   % 30 BPM to 300 BPM to account for variations/harmonics in someone with for example a 40 BPM or 200 BPM heartbeat.
settings.order       = 2;         % 4th-order band-pass; low order stays stable
settings.spikes      = 3;         % Shortest median window that removes 1-sample spikes
settings.polarity    = 'auto';    % Signal polarity grouped in either: 'auto' | 'peaks' | 'dips'

settings.window      = 8;         % 8 second window, allowing >= 5 beats even at 40 BPM
settings.newWindow   = 2;         % 2 seconds between each window.

settings.minBeats    = 4;         % Beats needed per window.
settings.minBeatSize = 0.5;       % Ignores peaks within 0.5 standard deviations of surroundings (standard deviation is based on window).
settings.maxCV       = 0.20;      % Max coefficient of variation at 20% to account for changes in heartbeat while filtering noise.
settings.minAutoC    = 0.40;      % Min periodicity.
settings.maxDisagree = 0.15;      % Max peak vs autocorrelation heart rate difference.
settings.minRaw      = 0.001;     % 0.001 volts minimum standard deviation. If lower, the amount of light reaching the sensor isn't changing.
settings.minFilter   = 0.0005;    % 0.0005 volts minimum standard deviation. Runs after raw to see if what's left is a heartbeat. Accounts for 12-bit converter.
settings.botRail     = 0.02;      % 0.02 volt buffer to catch signal hitting bottom rail.
settings.topRail     = 3.28;      % 0.02 volt buffer to catch signal hitting top rail.
settings.maxRailFrac = 0.01;      % Max fraction of samples at a rail.

settings.makePlots   = true;      % In case you want to run multiple times without windows popping up.

%% ---------------- Load and clean ----------------
raw = readtable(settings.input);
t = raw{:,1};
v = raw{:,2};

% Check: Blank/non-numeric rows would turn the filter output into NaN
ok = isfinite(t) & isfinite(v);
t = t(ok);  v = v(ok);

% Check: Interpolation needs strictly increasing, unique times.
[t, keptRows] = unique(t); % Really convenient function that both eliminates duplicates and sorts in ascending order.
v = v(keptRows);

% Check: Need at least one full analysis window
if t(end) - t(1) < settings.window
    error('Recording is only %.1f s long; need at least %g s.', t(end) - t(1), settings.window);
end

% Measures sensor recording speed.
fsRaw = 1 / median(diff(t));     % Median ignores occasional logging gaps
fprintf('Loaded %d samples, %.1f s, ~%.1f Hz\n', numel(t), t(end) - t(1), fsRaw);

% Check: Sample rate should comfortably exceed 2x the upper cutoff to properly capture heartbeat.
if fsRaw < 2.5 * settings.band(2)
    warning('Raw sample rate (%.1f Hz) is low for a %.1f Hz cutoff.', fsRaw, settings.band(2));
end

%% ---------------- Resample to uniform grid ----------------
% Filters assume equal time steps, but the logged data has jitter.
fs = settings.resampleHz;
tu = (t(1) : 1/fs : t(end)).';
vu = interp1(t, v, tu, 'linear'); % 1d linear interpolation of time vs volts.

%% ---------------- Remove spikes ----------------
% Median filter deletes random 1 reading spikes without affecting the pulse.
vs = medfilt1(vu, settings.spikes, 'truncate');

%% ---------------- Band-pass filter ----------------
% Butterworth band-pass filter. SOS form stays numerically stable with a cutoff this low relative to fs.
cutoffN = settings.band / (fs/2);  % Converts to a 0-1 scale, which is what butter needs.
[z, p, k] = butter(settings.order, cutoffN, 'bandpass');
[sos, g]  = zp2sos(z, p, k);

% filtfilt = zero phase, so beat times are not delayed. Usable for our filter since we are interpreting the heart rate once it has finished recording, so we have the end.
% Mean removed first to avoid a start-up transient.
vf = filtfilt(sos, g, vs - mean(vs));

%% ---------------- Signal polarity ----------------
% Depending on the circuit, a heartbeat can raise or lower the voltage. Blood in the finger absorbs light so less light goes to the detector. Sometimes this means lower voltage and sometimes higher depending on the sensor.
% We'll be using findpeaks() which only reads peaks, so we have to flip ones that create valleys.
minDist = round(fs * 60 / settings.maxBPM);     % No two beats closer than maxBPM allows

switch settings.polarity
    case 'peaks'
        pol = 1;
    case 'dips'
        pol = -1;
    otherwise
        % If looking in the wrong direction, you'll find peaks in the gaps between beats.
        cvUp = beatCV( vf, fs, minDist, settings.minBeatSize);
        cvDn = beatCV(-vf, fs, minDist, settings.minBeatSize);
        if cvDn < cvUp, pol = -1; else, pol = 1; end

        % Check: if neither orientation has enough beats, warn about the default.
        if isinf(cvUp) && isinf(cvDn)
            warning('Too few beats to choose polarity; defaulting to peaks. Set settings.polarity if wrong.');
        end
end

x = pol * vf;                              % Beats are now peaks regardless of what they were originally.
if pol == 1, polName = 'peaks'; else, polName = 'dips'; end
fprintf('Beats detected as voltage %s\n', polName);

%% ---------------- Windowed analysis ----------------
% Overlapping windows make it so that a bad stretch only rejects the windows it touches.
starts = (tu(1) : settings.newWindow : tu(end) - settings.window).';
nW = numel(starts);

[nBeats, bpmPeak, bpmAc, ibiCV, acPeak] = deal(nan(nW, 1));   % NaN = not measured. 0 would mean no heart beat so let's not use that.
reliable = false(nW, 1);   % Assumes every window is unreliable by default. Prove it wrong :)
reason   = strings(nW, 1); % Window grader.

for w = 1:nW
    idx    = tu >= starts(w) & tu < starts(w) + settings.window; % Checks every timestamp to see if it falls within the window.
    seg    = x(idx);       % Filtered pulse segment where findpeaks() and autoHR() run.
    rawSeg = vu(idx);      % Raw voltage segment to check if stuff hit the rails.
    dsSeg  = vs(idx);      % Spikes removed segment to check if there's even a pulse.

    % Check: Is the signal changing at all?
    if std(dsSeg) < settings.minRaw % When there's no pulse, the tiniest change in voltage can trigger a reading, so we stop that here.
        reason(w) = "flat signal (no finger?)";  continue
    end

    % Check: Is the detector saturated?
    if mean(rawSeg <= settings.botRail | rawSeg >= settings.topRail) > settings.maxRailFrac % Mean of a bunch of 1s and 0s is just the 1 (true) fraction.
        reason(w) = "detector saturated";  continue
    end

    % Check: Are we detecting random static noise or an actual heartbeat?
    % 12-bit converter splits 3.3V / 4095, so rounding may make it 0V or 0.0008V. Worst case standard deviation of the two is 0.0004V < settings.minFilter = 0.0005
    if std(seg) < settings.minFilter
        reason(w) = "no pulsatile signal in band";  continue
    end

    % Detect beats
    [~, locs] = findpeaks(seg, 'minPeakDistance', minDist, 'MinPeakProminence', settings.minBeatSize * std(seg));
    nBeats(w) = numel(locs);
    
    % Check: Are there enough beats? (>= settings.minBeats = 4)
    if nBeats(w) < settings.minBeats
        reason(w) = "too few beats";  continue
    end
    
    
    ibi        = diff(locs) / fs;          % Inter-beat intervals (s)
    bpmPeak(w) = 60 / median(ibi);         % Uses median to avoid possible missed/extra beats.
    ibiCV(w)   = std(ibi) / mean(ibi);     % Account for changes in heartbeat.

    % Heart rate estimate from waveform periodicity.
    [bpmAc(w), acPeak(w)] = autoHR(seg, fs, settings.minBPM, settings.maxBPM);

    % Run through every test and report all problems.
    fails = strings(0);
    if bpmPeak(w) < settings.minBPM || bpmPeak(w) > settings.maxBPM, fails(end+1) = "HR out of range";      end
    if ibiCV(w) > settings.maxCV,                                    fails(end+1) = "irregular intervals";  end
    if acPeak(w) < settings.minAutoC,                                fails(end+1) = "weak periodicity";     end

    % Check if peak HR and autocorrelation HR agree.
    if isnan(bpmAc(w)) || abs(bpmPeak(w) - bpmAc(w)) / bpmAc(w) > settings.maxDisagree
        fails(end+1) = "peak/autocorrelation disagree";
    end

    reliable(w) = isempty(fails);
    if reliable(w), reason(w) = "OK"; else, reason(w) = strjoin(fails, ", "); end
end

results = table(starts, starts + settings.window, nBeats, round(bpmPeak,1), round(bpmAc,1), round(ibiCV,3), round(acPeak,2), reliable, reason, 'VariableNames', {'Start_s', 'End_s', 'Beats', 'BpmPeaks', 'BpmAutocorrelation', 'CV', 'AutocorrelationCoefficient', 'Reliable', 'Reason'});
disp(results)

if any(reliable)
    fprintf('\nHeart rate: %.0f BPM (median of %d/%d reliable windows)\n', median(bpmPeak(reliable)), sum(reliable), nW);
else
    fprintf('\nNo reliable windows - reposition finger and re-record.\n');
end

%% ---------------- Log reliable readings ----------------
% Each reading is stamped at the middle of its window.
startTime = recordingStart(settings.input);
logT = table(startTime + seconds(starts(reliable) + settings.window/2), round(bpmPeak(reliable),1), round(acPeak(reliable),2), round(ibiCV(reliable),3), 'VariableNames', {'Timestamp','BPM','AutocorrelationPeak','IBI_CV'});
logT.Timestamp.Format = 'yyyy-MM-dd HH:mm:ss';

% Check: Do we even have reliable data?
if ~isempty(logT)
    % Check: Do names in old file match new table?
    if isfile(settings.output)
        oldVars = detectImportOptions(settings.output);
        if ~isequal(oldVars.VariableNames, logT.Properties.VariableNames)
            [folder, name, ext] = fileparts(settings.output);
            stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
            settings.output = fullfile(folder, [name '_' stamp ext]);
            warning('Existing log has different columns; writing to %s', settings.output);
        end
    end

    % If the output file already exists, we append data to the bottom of the existing file without deleting anything. If not, create a new file.
    if isfile(settings.output)
        writetable(logT, settings.output, 'WriteMode', 'append');
    else
        writetable(logT, settings.output);
    end
    fprintf('%d reliable readings written to %s\n', height(logT), settings.output);
end

%% ---------------- Plots ----------------
if settings.makePlots
    % Runs through the entire signal x and marks every heartbeat peak.
    [~, allLocs] = findpeaks(x, 'minPeakDistance', minDist, 'MinPeakProminence', settings.minBeatSize * madStd(x));
    centers = starts + settings.window/2;

    % Opens a new window titled "Heart Rate Processing".
    figure('Name', 'Heart Rate Processing', 'Color', 'w');

    % Plots time vs voltage untouched on the top graph.
    ax1 = subplot(3,1,1);
    plot(t, v, 'k');
    title('Raw signal'); ylabel('Voltage (V)'); grid on

    % Plots filtered heartbeat as a blue line then puts a marker on every heartbeat on that wave.
    ax2 = subplot(3,1,2);
    plot(tu, x, 'b'); hold on
    plot(tu(allLocs), x(allLocs), 'rv', 'MarkerFaceColor', 'r');
    title(sprintf('Filtered (%.1f-%.1f Hz), beats as %s', settings.band(1), settings.band(2), polName));
    ylabel('Amplitude (V)'); grid on

    % Plots grey circles on all heartrate estimates and overlays reliable ones with a green circle.
    subplot(3,1,3);
    plot(centers, bpmPeak, 'o', 'Color', [0.6 0.6 0.6]); hold on
    plot(centers(reliable), bpmPeak(reliable), 'go', 'MarkerFaceColor', 'g');
    ylim([settings.minBPM - 10, settings.maxBPM + 10]);   % Keep window from 30 to 210.
    title('Heart rate per window (green = reliable)');
    xlabel('Time (s)'); ylabel('BPM'); grid on

    linkaxes([ax1 ax2], 'x');
end

%% ---------------- Local functions ----------------
function s = madStd(x)
% Outlier-resistant std (scaled MAD). Written out since mad() needs the Statistics Toolbox and it's just one line anyways.
    s = 1.4826 * median(abs(x - median(x)));
end

% Beat-interval variability over the whole recording (lower = more regular).
function cv = beatCV(x, fs, minDist, promFrac)
% Check: madStd so a single artifact can't raise the threshold above the normal pulse amplitude.
    [~, locs] = findpeaks(x, 'minPeakDistance', minDist, 'MinPeakProminence', promFrac * madStd(x));
    if numel(locs) < 3          % need 2+ intervals for a spread
        cv = Inf;  return
    end
    ibi = diff(locs) / fs; % Record the inter-beat interval in seconds.
    cv  = std(ibi) / mean(ibi);
end

function [bpm, pk] = autoHR(seg, fs, minBPM, maxBPM)
% Heart rate from autocorrelation. pk = peak height and periodicity.
    seg = seg - mean(seg);                    % Centering data set around 0. Allows peak * peak and valley * valley to be +. Match = positive
    [r, lags] = xcorr(seg, 'coeff');          % Coeff scales r from -1.0 to 1.0, with a perfect match at for example lag 0 = 1.0.

    % Only lags matching a plausible heart rate
    keep = lags >= round(fs*60/maxBPM) & lags <= round(fs*60/minBPM);   % At fs = 50, this goes from 15-75 samples. This also lets us ignore lag 0 which would give us infinite BPM.
    r = r(keep);  lags = lags(keep);

    [pks, locs] = findpeaks(r);  % Finds peaks in the correlation coefficients within the sample range above, storing how high and where.

    % Check: No peaks or only negative peaks means a lot of clashing and no periodicity.
    if isempty(pks) || max(pks) <= 0
        bpm = NaN;  pk = 0;  return
    end

    % First strong peak, not the tallest, in case the second or third heartbeat falls in the range and is taller than the first.
    strong = find(pks >= 0.8 * max(pks), 1, 'first');
    pk  = pks(strong);
    bpm = 60 / (lags(locs(strong)) / fs);
end

function t0 = recordingStart(fileName)
% Start time from a file name like ..._20261124_153212.csv.
% Check: falls back to the current time if the file was renamed.
    tok = regexp(fileName, '(\d{8}_\d{6})', 'tokens', 'once');
    if isempty(tok)
        t0 = datetime('now');
    else
        t0 = datetime(tok{1}, 'InputFormat', 'yyyyMMdd_HHmmss');
    end
end