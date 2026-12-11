%% Benji SD - extract ms/bk in 200-600 window
xplot_globals; py_globals; et_globals;
%cd2dropbox _Yoram\Benji-2023\SD_all_ET;

cd('path/to/raw_et_data');

et_set_trange([-0.1,1]); 
ETRpar.MS.range=[0.08 2];
py_load_all *;

%% 
et_extract_msRT([0.2,0.6],'',[0.1,2]);

% xplot psyup 'msRT msr bkRT';
% et_compute_latency_fvM([200 600],[0.08 1]);
xplot psy; xplot 2table;
xplot addfld condi gx; enumtb.condi={'odd','wodd','match','other'};

writetable(tab, "ET_data/SD_leye_msbk200to600_raw.csv")

%% entire ms epoch for rate and smoothing
T_ms = save_long_epoch('M', ETRepochs);
T_ms.event(T_ms.event == 500) = 1;
writetable(T_ms, "ET_data/SD_leye_msEpoch_raw.csv");

%% entire blink epoch for rate and smoothing
T_ms = save_long_epoch('BLK', ETRepochs);
T_ms.event(T_ms.event == 500) = 1;
writetable(T_ms, "ET_data/SD_leye_bkEpoch_raw.csv");

%% right eye
et_exchange_eyes();
et_set_trange([-0.1,1]);
et_process([-0.1,1]);
et_extract_msRT([0.2,0.6],'',[0.1,2]);
et_extract_minmax('P',[0.5,0.8]);

% xplot psyup 'msRT msr bkRT';
% et_compute_latency_fvM([200 600],[0.08 1]);
xplot psy; xplot 2table;
xplot addfld condi gx; enumtb.condi={'odd','wodd','match','other'};

writetable(tab, "ET_data/SD_reye_msbk200to600_raw.csv")

%% entire ms epoch for rate and smoothing right eye
T_ms = save_long_epoch('M', ETRepochs);
T_ms.event(T_ms.event == 500) = 1;
writetable(T_ms, "ET_data/SD_reye_msEpoch_raw.csv");

%% entire blink epoch for rate and smoothing right eye
T_ms = save_long_epoch('BLK', ETRepochs);
T_ms.event(T_ms.event == 500) = 1;
writetable(T_ms, "ET_data/SD_reye_bkEpoch_raw.csv");

function T = save_long_epoch(fieldName, ETRepochs)
    % fieldName : string, name of the field in ETRepochs to extract (e.g., 'M')
    % ETRepochs : struct array with fields like gx, obs, M, etc.
    %
    % Returns a long table ready for R plotting with columns:
    % participant, condition, time_ms, event

    % Time vector (hard-coded here; could be an input if desired)
    time_vec = -100:2:1000;

    % Extract participant IDs and condition labels
    all_cond = string({ETRepochs.gx});
    all_PID  = string({ETRepochs.obs});
    all_sn   = string({ETRepochs.sn});
    all_obsi = string({ETRepochs.obsi});
    all_trial= string({ETRepochs.eind});

    % Extract the requested field dynamically
    all_data = vertcat(ETRepochs.(fieldName));  % numeric matrix, participants x time

    % Dimensions
    nP = numel(all_PID);   % number of participants
    nT = numel(time_vec);  % number of time points

    % Preallocate
    PID         = strings(nP*nT,1);
    type        = strings(nP*nT,1);
    sn_n        = zeros(nP*nT,1);
    trial_n     = zeros(nP*nT,1);
    time_ms     = zeros(nP*nT,1);
    event       = nan(nP*nT,1);

    % Fill long table
    idx = 1;
    for iP = 1:nP
        for iT = 1:nT
            PID(idx)         = all_PID(iP);
            sn_n(idx)        = str2double(all_sn(iP)) - 3 * (str2double(all_obsi(iP)) - 1);
            trial_n(idx)     = all_trial(iP);
            type(idx)        = all_cond(iP);
            time_ms(idx)     = time_vec(iT);
            event(idx)       = all_data(iP,iT);
            idx = idx + 1;
        end
    end

    % Combine into table
    T = table(PID, sn_n, trial_n, type, time_ms, event);
end
