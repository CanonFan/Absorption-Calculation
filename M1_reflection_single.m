%利用反射率和透射率计算总吸收
%一层膜，三个介质
clc
close all
clear all


% 环境参数定义
n0 = 1;
n1 = 1.45 - 3i;
n2 = 3.45 - 2i;

d1 = 200e-9;

% 定义物镜参数
NA = 0.5;
theta_max = asin(NA);
d = 1; %工作距离
rho = d * tan(theta_max);%物镜的半径

%可变参数
N = 20;%物镜光阑分成N个同心圆环
theta_start=0;%积分角度
dtheta = 1.5*pi/180;%积分角度的步长
theta_end = theta_max;%积分角度的终值

%菲涅尔公式计算

m=1;
lambda_start = 500e-9;
dlambda = 1e-9;
lambda_end = 10000e-9;

for lambda = lambda_start:dlambda:lambda_end

    Ir = 0;
    Ir_tot = 0;
    It = 0;
    Ii_tot = 0;


for theta = 30*pi/180; 
        theta0 = theta;
        %以n0 n1 n2
        %     d1
        %计算得到所有界面的反射率和透射率
        theta1 = asin(n0*sin(theta0)/n1);
        theta2 = asin(n0*sin(theta0)/n2);

        %首先计算s光
        [r01, t01] = s_light(n0, n1, theta0);
        [r12, t12] = s_light(n1, n2, theta1);

        %计算n0 n1 n2产生的r012和t012
        [r012, t012] = r_and_t_3layers(r01,t01,r12,t12,d1,n1,lambda,theta1);
      
        Rs012 = real(n0*cos(theta0)) * abs(r012)^2 ; %%反射光强
        Ts012 = real(n2*cos(theta2)) * abs(t012)^2 ; %%透射光强
        
        As(m) = 1-real(n0*cos(theta0)) * abs(r012)^2 /real(n0*cos(theta0))-...
         real(n2*cos(theta2)) * abs(t012)^2 /real(n0*cos(theta0));
        

        %下面计算p光
        [r01, t01] = p_light(n0, n1, theta0);
        [r12, t12] = p_light(n1, n2, theta1);

        %计算n0 n1 n2产生的r012和t012
        [r012, t012] = r_and_t_3layers(r01,t01,r12,t12,d1,n1,lambda,theta1);

        Rp012 = real(n0*cos(theta0)) * abs(r012)^2; %%反射光强
        Tp012 = real(n2*cos(theta2)) * abs(t012)^2;  %%透射光强

         Ap(m) = 1-real(n0*cos(theta0)) * abs(r012)^2 /real(n0*cos(theta0))-...
         real(n2*cos(theta2)) * abs(t012)^2 /real(n0*cos(theta0));
        
end
    m = m+1;

end

lambda = lambda_start:dlambda:lambda_end;
%plot(lambda,A)
figure, plot(lambda,As)
figure, plot(lambda,Ap)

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
