%利用稳态光功率计算吸收率，里面也要用吸收系数α
%三层结构，一层膜

clc
close all
clear all


% 环境参数定义
n0 = 1;
n1 = 1.45 - 3i;
n2 = 3.45 - 2i;

Z0 = 377;
c_const = 2.998e8;
epsilon0 = 8.85418e-12;
d1 = 200e-9;


% 定义物镜参数
NA = 0.5;
theta_max = asin(NA);
d = 1; %工作距离
rho = d * tan(theta_max);%物镜的半径

%可变参数
% N = 20;%物镜光阑分成N个同心圆环
theta_start=0;%积分角度
dtheta = 1.5*pi/180;%积分角度的步长
theta_end = theta_max;%积分角度的终值

%菲涅尔公式计算
m=1;
lambda_start = 500e-9;
dlambda = 1e-9;
lambda_end = 2000e-9;

for lambda = lambda_start:dlambda:lambda_end

    alpha1 = 4*pi/lambda*abs(imag(n1));

    Ir = 0;
    Ir_tot = 0;
    It = 0;
    Ii_tot = 0;
    A = 0;

    Ii_tot = 0;
    As = 0;
    Ap = 0;

    for theta = 30/180*pi
    theta = theta_end;

        theta0 = theta;
        %以n0 n1 n2
        %     d1
        %计算得到所有界面的反射率和透射率
        theta1 = asin(n0*sin(theta0)/n1);
        theta2 = asin(n0*sin(theta0)/n2);

        %首先计算s光
        [r01, t01] = s_light(n0, n1, theta0);
        r10 = -r01;
        [r12, t12] = s_light(n1, n2, theta1);

        %计算n0 n1 n2产生的r012和t012
        [r012, t012] = r_and_t_3layers(r01,t01,r12,t12,d1,n1,lambda,theta1);

        % Rs012 = r012*conj(r012)
        % Ts012 = real(n2*cos(theta2)/(n0*cos(theta0))) * abs(t012)^2
        % 1-Rs012-Ts012;


        %利用αI^2计算吸收率，步长为1e-5
        dx = d1 / 10000;
        AS = 0;
         %sigma = 2*2*pi/lambda*1/Z0*real(n1)*abs(imag(n1));
        sigma = 2*pi/lambda*c_const*epsilon0*2*real(n1)*(-imag(n1));% 选用exp(iwt)

        for x = 0: dx :d1
            delta1 = n1*2*pi/lambda*d1*cos(theta1);
            deltax = n1*2*pi/lambda*x*cos(theta1);
            E_forward = t01*exp(-1i*deltax)/(1- r10*r12*exp(-1i*2*delta1));
            E_back = t01*r12*exp(-1i*(2*delta1-deltax))/(1-r10*r12*exp(-1i*2*delta1));
            E_tot = E_forward + E_back;
            AS = AS + 0.5*real(sigma)*real((abs(E_forward)^2+abs(E_back)^2)*dx); %除以角度/cos(theta1)
        end

        
        %As为s偏振光的吸收总能量
        AS1(m) = AS / real(1/2*n0/Z0*cos(theta0))*abs(1)^2;

        %计算p光
        [r01, t01] = p_light(n0, n1, theta0);
        r10 = -r01;
        [r12, t12] = p_light(n1, n2, theta1);

        %计算n0 n1 n2产生的r012和t012
        [r012, t012] = r_and_t_3layers(r01,t01,r12,t12,d1,n1,lambda,theta1);

        % Rs012 = r012*conj(r012)
        % Ts012 = real(n2*cos(theta2)/(n0*cos(theta0))) * abs(t012)^2
        % 1-Rs012-Ts012;

        %利用αI^2计算吸收率，步长1e-5
        %利用0.5*σE^2计算吸收率
        dx = d1 / 10000;
        AP = 0;
        for x = 0: dx :d1
            delta1 = n1*2*pi/lambda*d1*cos(theta1);
            deltax = n1*2*pi/lambda*x*cos(theta1);
            E_forward = t01*exp(-1i*deltax)/(1 - r10 *r12*exp(-1i*2*delta1));
            E_back = t01*r12*exp(-1i*(2*delta1-deltax))/(1-r10*r12*exp(-1i*2*delta1));
            E_tot = E_forward + E_back;

            AP = AP + 0.5*real(sigma)*real((abs(E_forward)^2+abs(E_back)^2)*dx);%
            
        end

        AP1(m) =  AP/ real(1/2*n0/Z0*cos(theta0))*abs(1)^2;

        %A = A + (As+Ap)/2*(tan(theta+dtheta)^2 - tan(theta)^2);                  %总吸收功率
       % Ii_tot = Ii_tot + real(n0*cos(theta0))*(tan(theta+dtheta)^2 - tan(theta)^2);         %总入射功率

    end

   % Atot(m) = A/Ii_tot;
    m = m+1;

end

lambda = lambda_start:dlambda:lambda_end;
figure, plot(lambda,AS1)
figure, plot(lambda,AP1)

%s光反射系数,透射系数计算
%已经验证，计算没有问题

function [rs, ts, Rs, Ts] = s_light(n0, n1, theta0)
    theta1 = asin(n0*sin(theta0)/n1);

    rs = (n1*cos(theta1) - n0*cos(theta0)) / (n1*cos(theta1) + n0*cos(theta0));
    ts = 2*n0*cos(theta0) / (n1*cos(theta1) + n0*cos(theta0));
    Rs = rs^2;
    Ts = (n1*cos(theta1))/(n0*cos(theta0)) * ts^2;

end

%p光反射系数,透射系数计算
%已经验证，计算没有问题

function [rp, tp, Rp, Tp] = p_light(n0, n1, theta0)
    theta1 = asin(n0*sin(theta0)/n1);

    rp = (n1*cos(theta0) - n0*cos(theta1)) / (n1*cos(theta0) + n0*cos(theta1));
    tp = 2*n0*cos(theta0) / (n1*cos(theta0) + n0*cos(theta1));
    Rp = rp^2;
    Tp = (n1*cos(theta1))/(n0*cos(theta0)) * tp^2;

end

%计算下三层膜的反射系数和透射系数
%计算基础，下三层膜的反射系数和透射系数
%计算基础，上面两层介质膜的反射系数和透射系数
function [r, t] = r_and_t_3layers(r01,t01,r12,t12,d,n,lambda,theta)

    delta = 2*pi/lambda*n*d*cos(theta);%单倍光程差
    r = (r01+r12*exp(-i*2*delta))/(1+r01*r12*exp(-i*2*delta));
    t = t01*t12*exp(-i*delta)/(1+r01*r12*exp(-i*2*delta));

end