init = [-0.0515    0.9999    0.0815    0.0618    0.3846];
%     init = [-0.0494    1.0000    0.1205    0.0753    0.3832];
totalLength = 100;
pulseTime = 10;
pulseDur = 0.1;
pulseAmp = 0;
zt2 = [0 pulseTime - 0.001 pulseTime pulseTime + pulseDur pulseTime + pulseDur - 0.001 totalLength];
z2 = [0 0 pulseAmp pulseAmp 0 0];

[Tx, X] = ode45(@(t, y) burster(t, y, zt2, z2), [0 totalLength], init);

figure(1);
subplot(2, 1, 1); plot(zt2, z2);
subplot(2, 1, 2); plot(Tx, X(:, 1));
drawnow;