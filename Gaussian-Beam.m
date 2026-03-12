lambda = 4.6e-3;
w0 = 40e-3;
E0 = 1;
k = 2*pi/lambda;
z0 = pi*w0^2/lambda;

N = 1024;
L = 50*w0;
dx = L/N;
x =linspace(-L/2, L/2, N);
y =x;
[X,Y] =meshgrid(x,y);
r = X.^2 +Y.^2;

z = 0;
p = w0*sqrt(1 +(z/z0).^2);
U0 = ((E0.*w0)).*exp(-r ./ w0.^2);

mid = round(N/2);

figure;
subplot(1,2,1);
imagesc(x ./ w0, y ./ w0, abs(U0).^2);
axis image; colorbar;
title('Intensity at z = 0 m');
xlabel('x/w_0 (unitless)'); ylabel('y/w_0 (unitless)');
xlim([-3 3]);
ylim([-3 3]);

subplot(1,2,2);
plot(x ./ w0, abs(U0(mid,:)).^2);
grid on;
title('Cross section at z = 0 m');
xlabel('x/w_0 (unitless)');
ylabel('I/I0(unitless)');
xlim([-3 3]);

dk = 2*pi /L;
kx =(-N/2:N/2-1)*dk;
ky = kx;
[KX,KY] = meshgrid(kx,ky);
kz = ifftshift(k -(KX.^2 + KY.^2)./(2 *k) );

z = 0.5*z0;
U0_fft = fft2(U0);
H = exp(-1i .* kz*z);
Uz_fft = U0_fft .*H;
Uz = ifft2(Uz_fft);

figure;
subplot(1,2,1);
imagesc(x ./ w0, y./w0, abs(Uz).^2);
axis image; colorbar;
title(['Intensity at z = 0.5z0 m']);
xlabel('x/w_0 (unitless)'); ylabel('y/w_0 (unitless)');
xlim([-3 3]); ylim([-3 3]);

subplot(1,2,2);
plot(x./w0, abs(Uz(mid,:)).^2);
grid on;
title(['Cross section at z =  0.5z0 m']);
xlabel('x/w_0 (unitless)'); ylabel('I/I0(unitless)');
xlim([-3 3]);

z = z0;
U0_fft = fft2(U0);
H = exp(-1i .* kz * z);
Uz_fft = U0_fft .* H;
Uz = ifft2(Uz_fft);

figure;
subplot(1,2,1);
imagesc(x./w0, y./w0, abs(Uz).^2);
axis image; colorbar;
title(['Intensity at z = z0 m']);
xlabel('x/w_0 (unitless)'); ylabel('y/w_0 (unitless)');
xlim([-3 3]); ylim([-3 3]);

subplot(1,2,2);
plot(x ./ w0, abs(Uz(mid,:)).^2);
grid on;
title(['Cross section at z = z0 m']);
xlabel('x/w_0 (unitless)'); ylabel('I/I0(unitless)');
xlim([-3 3]);

f = -4*z0;
M = exp(-1i * k * (X.^2 +Y.^2) / (2*f));

figure('Position', [100 100 1400 400]);

U_3 = ifft2(fft2(U0) .* exp(-1i .* kz .* (3*z0)));
U_after3 = M.*U_3;
U_a1_3 = ifft2(fft2(U_after3) .* exp(-1i .* kz .* z0));
U_a4_3 = ifft2(fft2(U_after3) .* exp(-1i .* kz .* (4*z0)));
U_a6_3 = ifft2(fft2(U_after3) .* exp(-1i .* kz .* (6*z0)));

subplot(1,3,1);
imagesc(x/w0, y/w0, abs(U_a1_3).^2);
axis image; colorbar;
title('Mirror at 3z0: Intensity after z = 1z0');
xlabel('x/w_0 (unitless)'); ylabel('y/w_0 (unitless)');
xlim([-3 3]); ylim([-3 3]);

subplot(1,3,2);
imagesc(x/w0, y/w0, abs(U_a4_3).^2);
axis image; colorbar;
title('Mirror at 3z0: Intensity after z = 4z0');
xlabel('x/w_0 (unitless)'); ylabel('y/w_0 (unitless)');
xlim([-3 3]); ylim([-3 3]);

subplot(1,3,3);
imagesc(x/w0, y/w0, abs(U_a6_3).^2);
axis image; colorbar;
title('Mirror at 3z0: Intensity after z = 6z0');
xlabel('x/w_0 (unitless)'); ylabel('y/w_0 (unitless)');
xlim([-3 3]); ylim([-3 3]);

figure('Position', [100 100 1400 400]);

U_4 = ifft2(fft2(U0) .* exp(-1i .* kz .* (4*z0)));
U_after4 = M .* U_4;
U_a1_4 = ifft2(fft2(U_after4) .* exp(-1i .* kz .* z0));
U_a4_4 = ifft2(fft2(U_after4) .* exp(-1i .* kz .* (4*z0)));
U_a6_4 = ifft2(fft2(U_after4) .* exp(-1i .* kz .* (6*z0)));

subplot(1,3,1);
imagesc(x/w0, y/w0, abs(U_a1_4).^2);
axis image; colorbar;
title('Mirror at 4z0: Intensity after z = 1z0');
xlabel('x/w_0 (unitless)'); ylabel('y/w_0 (unitless)');
xlim([-3 3]); ylim([-3 3]);

subplot(1,3,2);
imagesc(x/w0, y/w0, abs(U_a4_4).^2);
axis image; colorbar;
title('Mirror at 4z0: Intensity after z = 4z0');
xlabel('x/w_0 (unitless)'); ylabel('y/w_0 (unitless)');
xlim([-3 3]); ylim([-3 3]);

subplot(1,3,3);
imagesc(x/w0, y/w0, abs(U_a6_4).^2);
axis image; colorbar;
title('Mirror at 4z0: Intensity after z = 6z0');
xlabel('x/w_0 (unitless)'); ylabel('y/w_0 (unitless)');
xlim([-3 3]); ylim([-3 3]);

figure('Position', [100 100 1400 400]);

U_5 = ifft2(fft2(U0) .* exp(-1i .* kz .* (5*z0)));
U_after5 = M .* U_5;
U_a1_5 = ifft2(fft2(U_after5) .* exp(-1i .* kz .* z0));
U_a4_5 = ifft2(fft2(U_after5) .* exp(-1i .* kz .* (4*z0)));
U_a6_5 = ifft2(fft2(U_after5) .* exp(-1i .* kz .* (6*z0)));

subplot(1,3,1);
imagesc(x/w0, y/w0, abs(U_a1_5).^2);
axis image; colorbar;
title('Mirror at 5z0: Intensity after z = 1z0');
xlabel('x/w_0 (unitless)'); ylabel('y/w_0 (unitless)');
xlim([-3 3]); ylim([-3 3]);

subplot(1,3,2);
imagesc(x/w0, y/w0, abs(U_a4_5).^2);
axis image; colorbar;
title('Mirror at 5z0: Intensity after z = 4z0');
xlabel('x/w_0 (unitless)'); ylabel('y/w_0 (unitless)');
xlim([-3 3]); ylim([-3 3]);

subplot(1,3,3);
imagesc(x/w0, y/w0, abs(U_a6_5).^2);
axis image; colorbar;
title('Mirror at 5z0: Intensity after z = 6z0');
xlabel('x/w_0 (unitless)'); ylabel('y/w_0 (unitless)');
xlim([-3 3]); ylim([-3 3]);

figure('Position', [100 100 1400 400]);

subplot(1,3,1);
plot(x/w0, abs(U_a1_3(mid,:)).^2, 'b', 'LineWidth', 1.5);
hold on;
plot(x/w0, abs(U_a4_3(mid,:)).^2, 'r', 'LineWidth', 1.5);
plot(x/w0, abs(U_a6_3(mid,:)).^2, 'g', 'LineWidth', 1.5);
grid on;
title('Intensity cross sections: Mirror at 3z0');
xlabel('x/w_0 (unitless)'); ylabel('I/I0(unitless)');
xlim([-3 3]);
legend('After z=1z0', 'After z=4z0', 'After z=6z0');

subplot(1,3,2);
plot(x/w0, abs(U_a1_4(mid,:)).^2, 'b', 'LineWidth', 1.5);
hold on;
plot(x/w0, abs(U_a4_4(mid,:)).^2, 'r', 'LineWidth', 1.5);
plot(x/w0, abs(U_a6_4(mid,:)).^2, 'g', 'LineWidth', 1.5);
grid on;
title('Intensity cross sections: Mirror at 4z0');
xlabel('x/w_0 (unitless)'); ylabel('I/I0(unitless)');
xlim([-3 3]);
legend('After z=1z0', 'After z=4z0', 'After z=6z0');

subplot(1,3,3);
plot(x/w0, abs(U_a1_5(mid,:)).^2, 'b', 'LineWidth', 1.5);
hold on;
plot(x/w0, abs(U_a4_5(mid,:)).^2, 'r', 'LineWidth', 1.5);
plot(x/w0, abs(U_a6_5(mid,:)).^2, 'g', 'LineWidth', 1.5);
grid on;
title('Intensity cross sections: Mirror at 5z0');
xlabel('x/w_0 (unitless)'); ylabel('I/I0(unitless)');
xlim([-3 3]);
legend('After z=1z0', 'After z=4z0', 'After z=6z0');%%%%%%%%%%%%%%