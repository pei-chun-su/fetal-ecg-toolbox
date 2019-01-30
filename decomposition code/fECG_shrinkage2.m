function  Om = fECG_shrinkage2(mbeats,x_up,OptimalShrinkageOpt,beta,num_nonlocal)

Om = compute_morph_nonlocal_median(x_up,mbeats, num_nonlocal, 1000);
rf = x_up-Om;
beats=mbeats;
Om = zeros(size(x_up));
RRI = diff(beats);
RRI = [RRI(1) RRI];
MaximalQT = ceil(max(diff(beats))/2);

tmp = find(beats>MaximalQT) ;
beats = beats(tmp) ;
RRI = RRI(tmp) ;

tmp = find(beats+MaximalQT<=length(x_up)) ;
beats = beats(tmp) ;
RRI = RRI(tmp) ;

V = [];
II = [];

for ii = 1:length(beats)
    % the QT interval is smaller than the RR interval
    % we should also use the information that the QT interval is
    % proportional to the RR interval
    idx = beats(ii)-MaximalQT: beats(ii) + MaximalQT ; %min(MaximalQT, RRI(ii)-Ev) ;
    V(:,ii) = x_up(idx);
    II = [II; idx] ;
end

Nbeat = size(V,2) ;
Z = squareform(pdist(RRI'));
%Z = squareform(pdist(V'));
[nn,~] = size(Z);
for i = 1:nn Z(i,i)=Inf; end


[bwl,~] = size(V);
bwl = floor(bwl*beta);

for s = 1:Nbeat
    
    %Z = V - V(:,s)*(ones(1,size(V,2)));
    %Z = sum(Z.^2);
    %Z(s)=Inf; 
    

    %[~,ind] = sort(Z(s,:),'ascend');
    [~,ind] = sort(Z(s,:),'ascend');
    Nidx = [s ind(1:bwl-1)];
    XN = V(:,Nidx);
    %shrinkage
    sigma = XN - median(XN,2)*(ones(1,size(XN,2)));
    sigma = sqrt(var(sigma(:)));
    [n_t, n_theta] = size(XN);
    beta = n_theta/n_t ;
    [ae,be,ce] = svd(XN'./(sigma*sqrt(n_t))) ;
    %[ae,be,ce] = svd(XN');
    lambdaOSe = diag(be) ;
    singvals = optimal_shrinkage(lambdaOSe,beta,OptimalShrinkageOpt, 1);
    %singvals = optimal_shrinkage(lambdaOSe,beta,OptimalShrinkageOpt);
    XN = sigma*sqrt(n_t).*(ae*diag(singvals)*ce(:,1:n_theta)')';
    %XN = (ae*diag(singvals)*ce(:,1:n_theta)')';
    %}
    %template = x_up((beats(s)-MaximalQT):(beats(s)+MaximalQT))';
    mid = MaximalQT+1;
    ZZZ = XN - XN(:,1)*(ones(1,size(XN,2)));
    ZZZ = sum(ZZZ.^2);
    
    [~,ind] = sort(ZZZ,'ascend');
    Nidx =Nidx(ind(1: num_nonlocal));
    XN = V(:,Nidx);
    
    u1 = median(XN(:,1:num_nonlocal),2);
    XN_to_add = u1;
    %reconstruction
    
    if s == 1
        left_overlap = 2;
        right_overlap = length(intersect(II(s+1,:),II(s,:)));
    elseif s == Nbeat
        left_overlap = length(intersect(II(s-1,:),II(s,:)));
        right_overlap = 2;
    else
        left_overlap = length(intersect(II(s-1,:),II(s,:)));
        right_overlap = length(intersect(II(s+1,:),II(s,:)));
    end
    
    if left_overlap <= 1; left_overlap = 2; end
    if right_overlap <= 1; right_overlap = 2; end
    
    loc = 1;
    
    
    W = ones(2*MaximalQT+1,1);
    W(1:left_overlap) = sin(linspace(0,pi/2,left_overlap)).^2;
    W(end:-1:end-right_overlap+1) = sin(linspace(0,pi/2,right_overlap)).^2;
    Om_toadd = (W.*XN_to_add)';
    Om(II(s,:)) = Om(II(s,:)) + Om_toadd;
    
end





