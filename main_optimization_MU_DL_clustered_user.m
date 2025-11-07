clear
%close all

ct = 1000;
snr=1;
Mvec=[1:5];
D = 10;
height = 3; %d 
snrvec = [0:5 : 30];
sigmanoise = 10^(-12);
M=3;
f = 28e9; % 28 GHz
c = 3e8; % speed of light
lambda = c/f; % free space wavelength 
eta = (c/4/pi/f)^2;
D_leng =2*D; 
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
        loc(1,1) = D_leng/M*rand(1,1)/4-3*D_leng/M/4; %D_leng/M*rand(1,1)-3*D_leng/M/2; %user 1 is in the left plane
        loc(3,1) = D_leng/M*rand(1,1)/4+D_leng/M/2;%D_leng/M*rand(1,1)+D_leng/M/2;
        loc(2,1) = D_leng/M*rand(1,1)-D_leng/M/2; %user 1 is in the left plane
        loc(:,2) = D*rand(M,1)-D/2; %width,
        
        %conventional antenna at the center
        conv = [0 0];
        Rsum_convx(cti) = sum(log2(1+rho*eta./(loc(:,1).^2+loc(:,2).^2+height^2)))/M; %sum rate
        
        %TDMA 
        Rsum_omax(cti) = sum(log2(1+rho*eta./(loc(:,2).^2+height^2)))/M; %sum rate
        Rmin_omax(cti) = min(log2(1+rho*eta./(loc(:,2).^2+height^2)))/M; %the minimal

        %pinching antenna with fixed locations 
        pin = loc(:,1);
        [Rminfixx(cti) Rallfixx(cti)] = rate_cal(M,pin,loc,height, phi,rho,eta);

        % % %exhaustive search - only for two users M=2
        % steppin = D_leng/M/100;
        % pinvec = [0 : steppin : D_leng/M];%[-D_leng/M/2 : steppin : D_leng/M/2];
        % 
        % Rsum_all=[];  Rmin_all=[];
        % for ip1 = 1 : length(pinvec)
        %     for ip2 = 1 : length(pinvec)
        %         pin = [pinvec(ip1)+seg_st(1);pinvec(ip2)+seg_st(2)]; 
        %         [Rmin_all(ip1,ip2) Rsum_all(ip1,ip2)] = rate_cal(M,pin,loc,height, phi,rho,eta);
        %      end
        % end 
        % %Rminx(cti) = max(max(Rmin_all)); 
        % [maxVal, linearIdx] = max(Rmin_all(:));
        % [row, col] = ind2sub(size(Rmin_all), linearIdx);
        % pin = [pinvec(row)+seg_st(1);pinvec(col)+seg_st(2)]; 
        % [Rminx(cti) Rsumx(cti)] = rate_cal(M,pin,loc,height, phi,rho,eta);

        %SCA based approach
        Pin_last = loc(:,1);% use the users' locations for initilization
        for isca = 1 : 5
            A = []; % No other constraints
            b = [];
            Aeq = []; 
            beq = []; 
            lb = [];
            ub = [];    
            x0 = [0;Pin_last]; 
            options = optimoptions('fmincon','Display', 'off','OptimalityTolerance',10^(-20), 'StepTolerance', 10^(-20), 'FunctionTolerance', 10^(-20));
            Pin_new = fmincon(@(x) -x(1),x0,A,b,Aeq,beq,lb,ub,@(x) myconssca(x,M,Pin_last, loc,height,rho,eta,seg_st,seg_end,phi),options);
            %[Pini Plast Pnew]
            Pin_last = Pin_new(2:end);
        end 
        [Rminscax(cti) Rallscax(cti)] = rate_cal(M,Pin_last,loc,height, phi,rho,eta);

        
    end
    Rsum_conv(snri) = mean(Rsum_convx); 
    Rminfix(snri) = mean(Rminfixx); 
    Rsumfix(snri) = mean(Rallfixx); 
    Rmin_oma(snri) = mean(Rmin_omax); 
    Rsum_oma(snri) = mean(Rsum_omax); 
    Rminsca(snri) = mean(Rminscax); 
    Rsumsca(snri) = mean(Rallscax);

end

plot(snrvec, Rsum_conv,snrvec, Rsum_oma,snrvec, Rsumfix, snrvec, Rsumsca)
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



function [c,ceq] = myconssca(x,M,Pin_last, loc,height,rho,eta,seg_st,seg_end,phi)
    t=x(1);
    Pin = x(2:end);
    
    for m =1 : M %M users   
        temp1 = loc(m,2)^2+height^2;

        z = Pin_last(m) - loc(m,1);
        % fmm = log(log(rho*eta) - log(z^2+temp1))...
        %     -2*z/(z^2+temp1)/(log(rho*eta/(z^2+temp1)))*(x(m+1)-Pin_last(m));
        
        if m == 1
            z = Pin_last(m+1) - loc(m,1);
            fm1plus1 =  log(1-exp(-phi*( z^2 + temp1)))...
                + 2*phi*z*exp(-phi*( z^2 + temp1 ))...
                /(1- exp(-phi*( z^2 + temp1 )) )*(x(m+2)-Pin_last(m+1));
            c(m,1) = t - fm1plus1 ...
                - log(log(1+rho*eta/((Pin(m)-loc(m,1))^2+loc(m,2)^2+height^2))); 
        elseif m == M
            z = Pin_last(m-1) - loc(m,1);
            fm1minu1 =  log(1-exp(-phi*( z^2 + temp1)))...
                + 2*phi*z*exp(-phi*( z^2 + temp1 ))...
                /(1- exp(-phi*( z^2 + temp1 )) )*(x(m)-Pin_last(m-1)); 
            c(m,1) = t - fm1minu1 ...
                - log(log(1+rho*eta/((Pin(m)-loc(m,1))^2+loc(m,2)^2+height^2)));
        else
            z = Pin_last(m-1) - loc(m,1);
            fm1minu1 =  log(1-exp(-phi*( z^2 + temp1)))...
                + 2*phi*z*exp(-phi*( z^2 + temp1 ))...
                /(1- exp(-phi*( z^2 + temp1 )) )*(x(m)-Pin_last(m-1));
            z = Pin_last(m+1) - loc(m,1);
            fm1plus1 =  log(1-exp(-phi*( z^2 + temp1)))...
                + 2*phi*z*exp(-phi*( z^2 + temp1 ))...
                /(1- exp(-phi*( z^2 + temp1 )) )*(x(m+2)-Pin_last(m+1));
            c(m,1) = t - fm1minu1 - fm1plus1 ...
                - log(log(1+rho*eta/((Pin(m)-loc(m,1))^2+loc(m,2)^2+height^2)));  
        end
    end
    c = [c; Pin-seg_end;seg_st - Pin];
    ceq = [];
end 