clear
%close all

ct = 5000;
snr=1;
Mvec=[1:5];
D = 10;
height = 3; %d 
snrvec = [0:5 : 30];
sigmanoise = 10^(-12);
M=2;
f = 28e9; % 28 GHz
c = 3e8; % speed of light
lambda = c/f; % free space wavelength 
eta = (c/4/pi/f)^2;
D_leng =4*D; 
phi=0.02;
NG = 40;

%generate the locations of the starting and ending points of segments
temp1 = [0: D_leng/M: (M-1)*D_leng/M]';
seg_st = temp1 - D_leng/2;
temp2 = [D_leng/M: D_leng/M: D_leng]';
seg_end = temp2 - D_leng/2;
 
for snri = 1 : length(snrvec)
    rho = 10^((snrvec(snri)-30)/10)/sigmanoise;
    sum1=0;sum2=0;sum3=0;
    Rallfixx=zeros(ct,1); Rminfixx=zeros(ct,1); 
    parfor cti = 1 : ct

        %generate the users' locations
        loc = zeros(M,2);    
        temp1 = D_leng/M*rand(M,1);
        loc(:,1) = temp1 + seg_st; %shift based on the starting point of segments
        loc(:,2) = D*rand(M,1)-D/2;  
        
        %conventional antenna at the center
        conv = [0 0];
        Rsum_convx(cti) = sum(log2(1+rho*eta./(loc(:,1).^2+loc(:,2).^2+height^2)))/M; %sum rate
        
        %TDMA 
        Rsum_omax(cti) = sum(log2(1+rho*eta./(loc(:,2).^2+height^2)))/M; %sum rate
        Rmin_omax(cti) = min(log2(1+rho*eta./(loc(:,2).^2+height^2)))/M; %the minimal

        %pinching antenna with fixed locations 
        pin = loc(:,1);
        [Rminfixx(cti) Rallfixx(cti)] = rate_cal(M,pin,loc,height, phi,rho,eta);

        % %exhaustive search - only for two users M=2
        steppin = D_leng/M/100;
        pinvec = [0 : steppin : D_leng/M];%[-D_leng/M/2 : steppin : D_leng/M/2];

        Rsum_all=[];  Rmin_all=[];
        for ip1 = 1 : length(pinvec)
            for ip2 = 1 : length(pinvec)
                pin = [pinvec(ip1)+seg_st(1);pinvec(ip2)+seg_st(2)]; 
                [Rmin_all(ip1,ip2) Rsum_all(ip1,ip2)] = rate_cal(M,pin,loc,height, phi,rho,eta);
             end
        end 
        %Rminx(cti) = max(max(Rmin_all)); 
        [maxVal, linearIdx] = max(Rmin_all(:));
        [row, col] = ind2sub(size(Rmin_all), linearIdx);
        pin = [pinvec(row)+seg_st(1);pinvec(col)+seg_st(2)]; 
        [Rminx(cti) Rsumx(cti)] = rate_cal(M,pin,loc,height, phi,rho,eta);
 
        
    end
    Rsum_conv(snri) = mean(Rsum_convx);
    Rmin(snri) = mean(Rminx);
    Rsum(snri) = mean(Rsumx);
    Rminfix(snri) = mean(Rminfixx); 
    Rsumfix(snri) = mean(Rallfixx); 
    Rmin_oma(snri) = mean(Rmin_omax); 
    Rsum_oma(snri) = mean(Rsum_omax);  

end

plot(snrvec, Rsumfix,snrvec, Rsum )
% figure 
% plot(pinvec,R2_snrx)

  
function [Rmin Rsum] = rate_cal(M,pin,loc,height, phi,rho,eta)
    for m = 1 : M
        if m == 1 % just one neighbour m+1
            dis_two = (pin(m:m+1,1)-loc(m,1)).^2+loc(m,2)^2+height^2; %two elements U_1
            term1 = exp(-phi*dis_two(2))...
                *log2(1+eta/dis_two(1)/(eta/dis_two(2)+1/rho)); %one interferences            
            term2 = (1-exp(-phi*dis_two(2)))*log2(1+rho*eta/dis_two(1)); %no interference
            Rate(m) = term1 + term2;
        elseif m == M % just one neighbour m-1
            dis_two = (pin(m-1:m,1)-loc(m,1)).^2+loc(m,2)^2+height^2; %two elements
            term1 = exp(-phi*dis_two(1))...
                *log2(1+eta/dis_two(2)/(eta/dis_two(1)+1/rho)); %one interferences            
            term2 = (1-exp(-phi*dis_two(1)))*log2(1+rho*eta/dis_two(2));%no interference
            Rate(m) = term1 + term2;
        else %for the users with two neighbours
            dis_three = (pin(m-1:m+1,1)-loc(m,1)).^2+loc(m,2)^2+height^2; %three elements
            term1 = exp(-phi*dis_three(1))*exp(-phi*dis_three(3))...
                *log2(1+eta/dis_three(2)/(eta/dis_three(1)+eta/dis_three(3)+1/rho)); %two interferences
            term2 = (1-exp(-phi*dis_three(1)))*exp(-phi*dis_three(3))...
                *log2(1+eta/dis_three(2)/(eta/dis_three(3)+1/rho)); %only Um+1 interfer
            term3 = exp(-phi*dis_three(1))*(1-exp(-phi*dis_three(3)))...
                *log2(1+eta/dis_three(2)/(eta/dis_three(1)+1/rho)); %only Um+1 interfer
            term4 = (1-exp(-phi*dis_three(1)))*(1-exp(-phi*dis_three(3)))...
                *log2(1+rho*eta/dis_three(2));
            Rate(m) = term1 + term2 + term3 + term4;
        end
    end
        
    Rmin = min(Rate);
    Rsum = sum(Rate);
end