%% Benji SD - extract EEG
py_globals; eg_globals;
cd('path/to/raw_eeg_et_data');
eg_artefact_rejection(120,60);
py_load_all('*');
eg_process([-0.1 1]);

for i = 1:length(trials)
    trials(i).obs = observers{trials(i).obsi};
    trials(i).exp = EEGepochs(i).exp;
    trials(i).sn = EEGepochs(i).sn;
end

tab = struct2table(trials);
writetable(tab, "EEG_data/SD_EEG_C3C4_raw.csv")

%% entire EEG epoch for rate and smoothing
longEEG = EEGEpochs_to_time_long(EEGepochs);
writetable(longEEG, "EEG_data/SD_EEG_Epoch_raw.csv");

function longTable = EEGEpochs_to_time_long(EEGEpochs)

    % Time vector (-100 to 1000 in 2 ms steps)
    time_ms = -100:2:1000;   % 1 x 551
    
    nTrials = numel(EEGEpochs);
    nTime   = numel(time_ms);
    
    totalRows = nTrials * nTime;
    
    % Preallocate
    obs_col  = strings(totalRows,1);   % <-- string as requested
    type_col = strings(totalRows,1);
    sn_col   = zeros(totalRows,1);
    eind_col = zeros(totalRows,1);
    time_col = zeros(totalRows,1);
    
    % Electrode columns
    Fp1 = zeros(totalRows,1);
    Fz  = zeros(totalRows,1);
    C3  = zeros(totalRows,1);
    Cz  = zeros(totalRows,1);
    Pz  = zeros(totalRows,1);
    O1  = zeros(totalRows,1);
    O2  = zeros(totalRows,1);
    C4  = zeros(totalRows,1);
    
    rowIdx = 1;
    
    for t = 1:nTrials
        
        rows = rowIdx:(rowIdx + nTime - 1);
        
        data = EEGEpochs(t).data(1:8, :);  % 8 x 551
        
        obs_col(rows)  = string(EEGEpochs(t).obs);
        sn_col(rows)   = EEGEpochs(t).sn;
        eind_col(rows) = EEGEpochs(t).eind;
        type_col(rows) = string(EEGEpochs(t).ev);
        time_col(rows) = time_ms(:);
        
        % Fill electrode columns (transpose because data is row-wise per electrode)
        Fp1(rows) = data(1,:)';
        Fz(rows)  = data(2,:)';
        C3(rows)  = data(3,:)';
        Cz(rows)  = data(4,:)';
        Pz(rows)  = data(5,:)';
        O1(rows)  = data(6,:)';
        O2(rows)  = data(7,:)';
        C4(rows)  = data(8,:)';
        
        rowIdx = rowIdx + nTime;
    end
    
    % Create table
    longTable = table( ...
        obs_col, sn_col, eind_col, type_col, time_col, ...
        Fp1, Fz, C3, Cz, Pz, O1, O2, C4, ...
        'VariableNames', ...
        {'obs','sn','eind','type','time_ms', ...
         'Fp1','Fz','C3','Cz','Pz','O1','O2','C4'});
     
end
