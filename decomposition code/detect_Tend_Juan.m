function Tend = detect_Tend_Juan(ECG,Rpeaks,fs)
RRI = diff(Rpeaks);
RRI = [RRI(1),RRI];
MaximalQTp = round(quantile(median(RRI),0.95)/2);
x0 = smooth(ECG,fs*0.03);
kk = floor(log2(length(x0)));
dwt = FWT_ATrou(x0,kk-5);
w4 = dwt(:,5);
w5 = dwt(:,6);
Tend = [];
for i = 1:length(Rpeaks)
   st = max(1,Rpeaks(i)-MaximalQTp+1);
   ed = min(length(x0),Rpeaks(i)+MaximalQTp-1);
   qrs4 = w4(st:ed);qrs5 = w5(st:ed);
   epiT4 = rms(qrs4)*0.25; epiT5 = rms(qrs5)*0.25;
   [~,locs] = find(abs(qrs4)>epiT4);
   if length(locs)>=2
       qrs = qrs4;
   else
       qrs = qrs5;
       [~,locs] = find(abs(qrs5)>epiT5);
   end
   Tloc = max(locs);
   if Tloc
    th = abs(qrs(Tloc)*0.3);
    Twave = qrs(Tloc:end);
    [~,loc] = find(abs(Twave)<th);
    loc = min(loc)+Tloc-1;
    Tend = [Tend,loc+st-1];
   end
   
end


end