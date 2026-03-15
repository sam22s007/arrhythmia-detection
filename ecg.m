fid = fopen('100.dat','r');
A = fread(fid,[3,inf],'uint8');
fclose(fid);

M1 = bitshift(A(2,:),8) + A(1,:);
M2 = bitshift(A(3,:),8) + bitshift(A(2,:),-4);

M1 = bitand(M1,4095);
M2 = bitand(M2,4095);

M1(M1>2047) = M1(M1>2047) - 4096;
M2(M2>2047) = M2(M2>2047) - 4096;

data = [M1;M2];
ecgval = data(1,:); 
Fs = 360; t = (0:length(ecgval)-1)/Fs; 
plot(t,ecgval) 
xlabel('Time (s)')
ylabel('Amplitude')
title('ECG Signal')
figure;
t_5=t(t<=5); 
plot(t_5,ecgval(1:length(t_5)));
xlabel('Time (s)')
ylabel('Amplitude')
title('ECG Signal(First 5 seconds)');
[b0,a0] = butter(2,0.5/(Fs/2),'high');
ecg_baseline_removed = filtfilt(b0,a0,ecgval(1:length(t_5)));
figure; 
plot(t_5,ecg_baseline_removed(1:length(t_5)));
xlabel('Time (s)')
ylabel('Amplitude') 
title('Baseline Removed ECG') 
low = 5;
high = 15;
[b,a] = butter(4,[low high]/(Fs/2),'bandpass');
filtered_ecg = filtfilt(b,a,ecg_baseline_removed);
figure; 
plot(t_5,filtered_ecg(1:length(t_5)));
xlabel('Time (s)')
ylabel('Amplitude')
title('Filtered ECG Signal')
normalised_ecg = filtered_ecg / max(abs(filtered_ecg));
figure;
plot(t_5,normalised_ecg(1:length(t_5)));
xlabel('Time (s)') 
ylabel('Amplitude') 
title('Normalised & Filtered ECG Signal')
[pks,locs] = findpeaks(normalised_ecg,'MinPeakHeight',0.5,'MinPeakDistance',Fs*0.6);
figure
plot(t_5,normalised_ecg)
hold on
plot(t_5(locs),pks,'ro','MarkerSize',8)

xlabel('Time (s)')
ylabel('Amplitude')
title('Detected R Peaks')
legend('ECG','R Peaks')
num_beats = length(locs);
fprintf('Number of beats in 5 seconds: %d\n',num_beats);
heart_rate = (num_beats/5)*60;
fprintf('Estimated Heart Rate: %.2f BPM\n',heart_rate);
ecg_baseline_removed = filtfilt(b0,a0,ecgval);
filtered_ecg = filtfilt(b,a,ecg_baseline_removed);
normalised_ecg = filtered_ecg / max(abs(filtered_ecg));
[pks,locs] = findpeaks(normalised_ecg,...
    'MinPeakHeight',0.25,...
    'MinPeakDistance',round(0.4*Fs));
pre_samples = round(0.2*Fs);
post_samples = round(0.4*Fs);
beats = [];

for i = 2:length(locs)-1
    
    start_idx = locs(i) - pre_samples;
    end_idx   = locs(i) + post_samples;
    
    if start_idx > 0 && end_idx <= length(normalised_ecg)
        beat = normalised_ecg(start_idx:end_idx);
        beats = [beats; beat];
    end
    
end
figure;
plot(beats')
title('Segmented Heartbeats')
xlabel('Samples')
ylabel('Amplitude')
f_mean = mean(beats,2);
f_std = std(beats,0,2);
f_var=var(beats,0,2);
f_max=max(beats,[],2);
f_min=min(beats,[],2);
f_ptp=f_max-f_min;
f_energy=sum(beats.^2,2);
f_rms = sqrt(mean(beats.^2,2));
f_skew=skewness(beats,0,2);
f_kurt = kurtosis(beats,0,2);
RR = diff(locs)/Fs;
RR = RR(1:size(beats,1));
RR=RR';
f_mav = mean(abs(beats),2);
f_wl = sum(abs(diff(beats,1,2)),2);
f_zc = sum(diff(sign(beats),1,2)~=0,2);
p = abs(beats)./sum(abs(beats),2);
f_entropy = -sum(p.*log(p+eps),2);
features = [f_mean f_std f_var f_max f_min f_ptp f_energy ...
            f_rms f_skew f_kurt RR f_mav f_wl f_zc f_entropy];
fid = fopen('100.atr','r');
A = fread(fid,[2,inf],'uint8')';
fclose(fid);
ann_samples = [];
ann_types = [];
i = 1;
time = 0;
while i < size(A,1)   
    code = bitshift(A(i,2),-2);
    value = bitand(A(i,2),3)*256 + A(i,1);
    if code == 59
        i = i + 3;
        continue
    end
    time = time + value;
    ann_samples = [ann_samples; time];
    ann_types = [ann_types; code];
    i = i + 1;
end
labels = [];
for i = 1:length(ann_types)
    if ann_types(i) == 1
        labels = [labels; 'N'];   % Normal
    elseif ann_types(i) == 5
        labels = [labels; 'V'];   % PVC
    elseif ann_types(i) == 7
        labels = [labels; 'A'];   % Atrial
    else
        labels = [labels; 'O'];   % Other
    end
end
beat_labels = [];
for i = 1:length(locs)
    [~,idx] = min(abs(ann_samples - locs(i)));
    beat_labels = [beat_labels; labels(idx)];
end
beat_labels = beat_labels(2:length(locs)-1);
numeric_labels = zeros(length(beat_labels),1);
for i = 1:length(beat_labels)
    if beat_labels(i) == 'N'
    numeric_labels(i) = 0;
elseif beat_labels(i) == 'V'
    numeric_labels(i) = 1;
elseif beat_labels(i) == 'A'
    numeric_labels(i) = 2;
else
    numeric_labels(i) = 3;
end
end
dataset = [features numeric_labels];
writematrix(dataset,'ecg_features.csv');
