clear
%close all

ct = 5000;
snr=1;
Mvec=[1:5];
D = 10;
height = 3; %d 
snrvec = [0:5 : 30];
sigmanoise = 10^(-12);
M=5;
f = 28e9; % 28 GHz
c = 3e8; % speed of light
lambda = c/f; % free space wavelength 
eta = (c/4/pi/f)^2;
D_leng =4*D; 
phi=0.04;
NG = 40;
varphi = (sqrt(5)-1)/2;
epsilon = 0.02;

%generate the locations of the starting and ending points of segments
temp1 = [0: D_leng/M: (M-1)*D_leng/M]';
seg_st = temp1 - D_leng/2;
temp2 = [D_leng/M: D_leng/M: D_leng]';
seg_end = temp2 - D_leng/2;

for snri = 1 : length(snrvec)
    rho = 10^((snrvec(snri)-30)/10)/sigmanoise;
    sum1=0;sum2=0;sum3=0;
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

        %pinching antenna with fixed locations 
        pin = loc(:,1);
        tempm=zeros(M,1);
        for m = 1 : M
            tempm(m) = rate_cal(m,M,pin,loc,height, phi,rho,eta);  
        end
        Rsum_fixx(cti) = sum(tempm);%tempm(2);%

     
            

    end
    Rsum_conv(snri) = mean(Rsum_convx);
    Rsum_fix(snri) = mean(Rsum_fixx); 
    Rsum_oma(snri) = mean(Rsum_omax);
  
end

plot(snrvec, Rsum_conv, snrvec, Rsum_oma,snrvec, Rsum_fix)
% figure 
% plot(pinvec,R2_snrx)

 
function [Rate] = rate_cal(m,M,pin,loc,height, phi,rho,eta) 
%different to downlink cases, this function is to generate one user's data rate
     
    if m == 1 % just one neighbour m+1
        dis_two = (pin(m,1)-loc(m:m+1,1)).^2+loc(m,2)^2+height^2; %two elements U_1
        term1 = exp(-phi*dis_two(2))...
            *log2(1+eta/dis_two(1)/(eta/dis_two(2)+1/rho)); %one interferences            
        term2 = (1-exp(-phi*dis_two(2)))*log2(1+rho*eta/dis_two(1)); %no interference
        Rate = term1 + term2;
    elseif m == M % just one neighbour m-1
        dis_two = (pin(m,1)-loc(m-1:m,1)).^2+loc(m,2)^2+height^2; %two elements
        term1 = exp(-phi*dis_two(1))...
            *log2(1+eta/dis_two(2)/(eta/dis_two(1)+1/rho)); %one interferences            
        term2 = (1-exp(-phi*dis_two(1)))*log2(1+rho*eta/dis_two(2));%no interference
        Rate = term1 + term2;
    else %for the users with two neighbours
        dis_three = (pin(m,1)-loc(m-1:m+1,1)).^2+loc(m,2)^2+height^2; %three elements, three users
        term1 = exp(-phi*dis_three(1))*exp(-phi*dis_three(3))...
            *log2(1+eta/dis_three(2)/(eta/dis_three(1)+eta/dis_three(3)+1/rho)); %two interferences
        term2 = (1-exp(-phi*dis_three(1)))*exp(-phi*dis_three(3))...
            *log2(1+eta/dis_three(2)/(eta/dis_three(3)+1/rho)); %only Um+1 interfer
        term3 = exp(-phi*dis_three(1))*(1-exp(-phi*dis_three(3)))...
            *log2(1+eta/dis_three(2)/(eta/dis_three(1)+1/rho)); %only Um+1 interfer
        term4 = (1-exp(-phi*dis_three(1)))*(1-exp(-phi*dis_three(3)))...
            *log2(1+rho*eta/dis_three(2));
        Rate = term1 + term2 + term3 + term4;
    end
    
        
   
end
 
 