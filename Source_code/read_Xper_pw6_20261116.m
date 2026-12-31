% Read and convert XPER PW6 files from binary to ECG and pressure channels
% Reads .PW6 files
% Created by: Rebecca Vanderpool and Nick Rahaghi
% Edited 9/15/2017 to reflect addition of output flags and also if running
% out of values as set forth by startpoint, uses backwards counting from
% endpoint. 
% Edited (3/30/2018) and then 2/10/2019 to read new pws files

close all 
clear all
clc

shift = 2; 
startingpoint = 2342; 
% wavelen = 2342
tsampfreq = 250;
wavelen = 20*tsampfreq;
numwaves = 5;

deID_name = 'Subject_001';

%%% get a list of files in the current folder that are PW6
S.pathname2 = uigetdir(pwd, 'Select Folder');
d = dir(fullfile(S.pathname2, '*.PW6'));
str = {d.name};

[idx, tf] = listdlg( ...
    'PromptString','Select File:', ...
    'SelectionMode','single', ...
    'ListString', str);


for file_num = idx %% select the file index 

    % Read Header
    filename = str{file_num};
    %%% Filename to write the results
    [filepath,name,~] = fileparts(str{file_num});
    filename_write = [name '.csv']; 
    fid = fopen(filename,'r');
    headerlen  = 2342;
    for k=1:headerlen
        hed(k) = fread(fid,1,'char');
    end
    wave.header = char(hed);
    fclose(fid);

    wave.name = wave.header(1:30);
    wave.mrn = wave.header(31:40);
    wave.ordering = wave.header(60:90);
    wave.exam = wave.header(90:120);
    wave.date = wave.header(120:130);
    wave.time = wave.header(133:140);
    wave.filename = filename;
    
    %%% reset name if needed
    wave.name = deID_name;

    % unelegant but starting over for reading in the numerics;
    fid = fopen(filename,'r');

    % Theses lines are KEY- they shift the frame by two bytes which is
    % important otherwise nothing comes out right

    junk = fread(fid,shift,'uchar');



    notdone = 1;
    indx = 0;
    while(notdone)
        newread = fread(fid,1,'float');
        if(length(newread) == 0)
            notdone = 0;
        else
            indx = indx+1;
            vals(indx) = newread;
        end

    end
    fclose(fid);
    
    wave.vals = vals;
    % Search for text
    % load the text
    fid = fopen(filename,'r');
    notdone = 1;
    indx = 0;
    while(notdone)
        newread = fread(fid,1,'char');
        if(length(newread) == 0)
            notdone = 0;
        else
            indx = indx+1;
            texts(indx) = newread;
        end

    end
    fclose(fid);
    wave.text = char(texts);


    % Need to implement name finding- this is very crude and may not correspond to the channel    
    start_ch_index = 6909;
    for ch_index = 0:21
        wave.ch{ch_index+1} = char(texts((ch_index*56)+(start_ch_index:(start_ch_index+3))));
    end

    %%% get name of the condition
    wave.condition = char(texts(2999:(2999+29)));

    
    % Now we search for the waveforms

    len = length(wave.vals);

    numwaves = floor((len-startingpoint)/wavelen);


    if(~(length(wave.vals) >= (startingpoint + (numwaves*wavelen))))
         wavestartpoint(1) = length(wave.vals)-(numwaves*wavelen);
         for k = 2:numwaves
                wavestartpoint(k) = wavestartpoint(k-1)+wavelen;
         end
         flags.method = 'Backwards From End';
         mfflag = 1;

    else
         wavestartpoint(1) = startingpoint;
         for k = 2:numwaves
                wavestartpoint(k) = wavestartpoint(k-1)+wavelen;
         end
         flags.method = 'Set Start Point';
         mfflag = 0;


    end



    % pull waves at specified points and save
     for k = 1:numwaves-1
                wave.waveform(k,:) = wave.vals(wavestartpoint(k)+1:wavestartpoint(k+1));
     end

    wave.waveform(numwaves,:) = wave.vals(wavestartpoint(numwaves)+1:wavestartpoint(numwaves)+wavelen);
    wave.numforms = numwaves;
    wave.startingpoints = wavestartpoint;
    
    figure

    for k = 1:numwaves
        subplot(numwaves,1,k);
        plot(wave.waveform(k,:));

    end


end

%%% sets the channel names. -- currently hard coded but can change for
%%% sepecific institutions standard setup
channels =  {'ECG1', 'ECG2', 'ECG3', wave.ch{18}, wave.ch{19}};

channels = strrep(channels, char(0), '');
% Write custom header rows
fid = fopen(filename_write, 'w'); 

fprintf(fid,'%s\n', strjoin({'Subject name', wave.name}, ','));
fprintf(fid,'%s\n', strjoin({'Condition', wave.condition}, ','));
fprintf(fid,'%s\n', strjoin({'Time Resolution', num2str((1/tsampfreq)*1000)}, ','));
fprintf(fid,'------ Start PW6 ---------\n');
fprintf(fid, '%s\n', strjoin(channels, ','));
fclose(fid);

% Append numeric data starting on row 5
dlmwrite( ...
    filename_write, ...
    wave.waveform', ...
    '-append');