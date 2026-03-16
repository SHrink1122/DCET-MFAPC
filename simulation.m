mu = 7.05; tau = 0.4; rou = 0.1; G = 1.5; Ts = 0.005; sigma = 0; L = 1; lamda = 7.772;mudf=0.005;mydf = 4.5;delta=0.0005;k_c = 3;k_r = 2;chi = 0.9;h=300;
d0(1) = 8; d0(2) = 16; d0(3) = 24; d0(4) = 32; d0(5) = 40;mqdf = 16;
k_c(1,1) = 3;k_c(2,1) = 3;k_c(3,1) = 3;k_c(4,1) = 3;k_c(5,1) = 3;
k_r(1,1) = 2;k_r(2,1) = 2;k_r(3,1) = 2;k_r(4,1) = 2;k_r(5,1) = 2;
x0(1) = 40.6; v0(1) = 1.2;
x(1,1) = 32.6; x(2,1) = 23.2; x(3,1) = 16.1; x(4,1) = 7.8; x(5,1) = 0;
v(1,1) = 1; v(2,1) = 1; v(3,1) = 1; v(4,1) = 1; v(5,1) = 1;
u(1,1) = 0; u(2,1) = 0; u(3,1) = 0; u(4,1) = 0; u(5,1) = 0;
phi(1,1) = 2; phi(2,1) = 2; phi(3,1) = 2; phi(4,1) = 2; phi(5,1) = 2;
y0(1) = x0(1) + L*v0(1);
a0(2) = (-3)*(v0(1)^3) + 0.1*x0(1);
v0(2) = a0(2)*Ts + v0(1);
x0(2) = v0(2)*Ts + x0(1);
y0(2) = x0(2) + L*v0(2);

for i=1:1:5 
    a(i,1) = (-3)*(v(i,1)^3) + 0.1*x(i,1) + u(i,1); 
    a(i,2) = a(i,1);
    x(i,2) = x(i,1);
    v(i,2) = v(i,1);
    u(i,2) = u(i,1);
    u(i,3) = u(i,1);
    index_kc(i) = 1;
    index_kr(i) = 1;
    phi(i,2) = phi(i,1);
    phi(i,3) = phi(i,1)
    y(i,1) = x(i,1) + L*v(i,1);
    y(i,2) = y(i,1);
    y_hat(i,1) = y(i,1);y_hat(i,2) = y(i,2); y_hat(i,3) = y(i,2);
    y_est(i,1) = y(i,1);y_est(i,2) = y(i,2); y_est(i,3) = y(i,2); 
    e(i,1)= y0(1)-d0(i)-y(i,1);
    e(i,2)= y0(2)-d0(i)-y(i,2);
    c(i,1) = 0; c(i,2) = 0; c(i,3) = 0;
    miu(i,1)= 0;miu(i,2)= 0;miu(i,3)= 0; 
    delta_u(i,3) =0;
end
for k=3:1:100000
    a0(k) = (-3)*(v0(k-1)^3) + 0.1*x0(k-1);
    v0(k) = a0(k)*Ts + v0(k-1);
    x0(k) = v0(k)*Ts + x0(k-1);
    y0(k) = x0(k) + L*v0(k);
    for i=1:1:5
        v(i,k) = a(i,k-1)*Ts + v(i,k-1);
        x(i,k) = v(i,k-1)*Ts + x(i,k-1);
        y(i,k) = x(i,k) + L*v(i,k);
        y_hat(i,k) = y(i,k_c(i,index_kc(i)));
        if k == (k_r(i,index_kr(i))+1)
            phi(i,k) = phi(i,k_r(i,index_kr(i)))+delta_u(i,k-1)*tau*(y_hat(i,k)-y_hat(i,k-1)-delta_u(i,k-1)*phi(i,k-1))/(delta_u(i,k-1)^2+mu);
            if (abs(phi(i,k))<=sigma) || (abs(delta_u(i,k-1))<=sigma)
                phi(i,k) = phi(i,1);
            end
        else
            phi(i,k) = phi(i,k_r(i,index_kr(i))+1);
        end
        u(i,k) = u(i,k_r(i,index_kr(i)));
        z(k)=rou*phi(i,k)*(y0(k)-d0(i)-y(i,k_c(i,index_kc(i)))-G*(y(i,k_c(i,index_kc(i)))-y_est(i,k)))/(phi(i,k)^2+lamda);
        if abs(z(k))>=delta*abs(u(k_r(i,index_kr(i))))+mudf
            index_kr(i) = index_kr(i)+1;k_r(i,index_kr(i)) = k;
            u(i,k_r(i,index_kr(i)))=u(i,k_r(i,index_kr(i)-1))+z(k);
        end
        delta_u(i,k) = u(i,k)-u(i,k-1);
        c(i,k) = y(i,k) - y(i,k_c(i,index_kc(i)));
        miu(i,k+1)=chi*miu(i,k)+mydf-abs(c(i,k));
        if (abs(c(i,k))>=(abs(miu(i,k))/h+mqdf))||(k ==k_r(i,index_kr(i)))||(k == (k_r(i,index_kr(i))+1))
            index_kc(i) = index_kc(i)+1;k_c(i,index_kc(i)) = k;
        end
        a(i,k) = (-3)*(v(i,k)^3) + 0.1*x(i,k) + u(i,k);
        e(i,k)= y0(k)-d0(i)-y(i,k);
        y_est(i,k+1) = y_est(i,k)+phi(i,k)*(u(i,k)-u(i,k-1))+G*(y(i,k_r(i,index_kr(i)))-y_est(i,k));
 end
end

y0_sampled = y0(1:downsample_factor:end);
y_sampled = y(:, 1:downsample_factor:end); 
figure(1)
plot(time_sampled, y0_sampled, 'r', 'linewidth', 1)
axis([1, 100, 0, 250])
xticks(linspace(0, 100, 6)); 
yticks(linspace(0, 250, 5)); 
xlabel('time(s)', 'FontWeight', 'bold') 
ylabel('System Output', 'FontWeight', 'bold')
hold on
plot(time_sampled, y_sampled(1, :), 'b', 'linewidth', 1)
plot(time_sampled, y_sampled(2, :), 'g', 'linewidth', 1)
plot(time_sampled, y_sampled(3, :), 'y', 'linewidth', 1)
plot(time_sampled, y_sampled(4, :), 'Color', '#A500EB', 'linewidth', 1)
plot(time_sampled, y_sampled(5, :), 'Color', [0.8500 0.3250 0.0980], 'linewidth', 1)
lgd = legend('y0(k)', 'y1(k)', 'y2(k)', 'y3(k)', 'y4(k)', 'y5(k)', 'Location', 'northeast');
lgd.BoxFace.ColorType = 'truecoloralpha'; 
lgd.BoxFace.ColorData = uint8([255; 255; 255; 200]); 
