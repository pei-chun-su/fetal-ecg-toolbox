function [Tend, Qp, BAD] = EstQT(YY, locsf, fs) ;

	% Based on Zhang & Manriquez & Medigue & Papelier & Sorine 2006 TBME
%LL = 0.2 ;
%LLen = LL* fs ;

% when fs=250, w = 32 as is indicated in the paper
w = ceil(fs*0.128) ;
% when fs=250, p = 4 as is indicated in the paper
p = ceil(fs*0.016) ;
% when fs=250, lambda = 6 as is indicated in the paper
lambda = ceil(fs*0.024) ;



Tend = [] ;
Qp = [] ;
BAD = [] ;

% in the paper, the fs = 250. In our case, fs = 200, which is 4/5 of 250.
for jj = 1:length(locsf)-1
   	RRi = locsf(jj+1) - locsf(jj) ;
   
   	if RRi < 220*fs/250 & RRi >= 84*fs/250
       	ka = locsf(jj) + floor(RRi*0.15) + round(37*fs/250) ;
       	kb = locsf(jj) + ceil(RRi*0.7) - round(9*fs/250) ;
	elseif RRi <= 84*fs/250
			% this is a new step, to avoid very short intervals
       	ka = locsf(jj) + floor(RRi*0.1) + round(23*fs/250) ;
       	kb = locsf(jj) + ceil(RRi*0.5) - round(5*fs/250) ;
   	elseif RRi >= 220*fs/250
      	ka = locsf(jj) + round(70*fs/250) ;
       	kb = locsf(jj) + ceil(RRi*0.2) + round(101*fs/250) ;
   	end
   
   	if kb <= ka     
        % random guess
       	BAD = [BAD jj] ; 
        Tend(jj) = locsf(jj)+round(70*fs/250) ;
   	else
       	A = [] ;
       	for kk = ka:kb
           	bar_sk = mean(YY(kk-p:kk+p)) ;
           	A(kk-ka+1) = sum(YY(kk-w+1:kk) - bar_sk) ;
       	end

       	[~, k1] = max(A) ; [~, k2] = min(A) ;

       	if abs(YY(k1)/YY(k2)) < lambda & abs(YY(k1)/YY(k2)) > 1/lambda
           	k3 = max(k1,k2) ;
       	else
           	if abs(YY(k1)) > abs(YY(k2)) ; 
				k3 = k1 ; 
			else ; 
				k3 = k2 ; 
			end
       	end
       	Tend(jj) = ka -1 + k3 ;
   	end

   	idx = max(1,locsf(jj)-ceil(0.07*fs)):locsf(jj) ;
   	[~, tmp] = min(YY(idx)) ;
    Qp(jj) = max(locsf(jj)-ceil(0.07*fs))-1+tmp ;

end	

	% pad the last one. We will miss one beat in the last day
Tend(length(locsf)) = locsf(end)+50 ;
Qp(length(locsf)) = locsf(end)-10 ;
