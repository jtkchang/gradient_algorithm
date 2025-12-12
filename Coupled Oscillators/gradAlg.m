% Step 1: Estimate a set of control variable histories, u(t)
amplitude = 4;
tf = 30;
totalLength = 200;

W = 100;
epsilon = .001;

iterations = 1000;

z = amplitude * rand(tf * 10 + 1, 1) - amplitude / 2;

z3 = 0;
i3 = 0;

finalSize = totalLength * 10 + 1;

iTemp = zeros(iterations, 1);
iTemp2 = zeros(iterations, 1);
dist = zeros(iterations, 1);
ap = zeros(iterations, 1);

lengthStorage = zeros(finalSize, iterations);

zt = linspace(0, tf, tf * 10 + 1);
zt2 = linspace(0, totalLength, totalLength * 10 + 1);
zt3 = linspace(0, totalLength, finalSize);

init = [94.60213538, 89.81020185, 73.59351333, 42.10441698, 15.95562602, ...
    0.90031848, 0.97012634, 0.98778927, 0.93095674, 0.66539153, 0.56511999, ...
    0.62430427, 0.69325086, 0.74828279, 0.74428551, 0.23054029, 0.19088190, ...
    0.13901896, 0.07985385, 0.06906795];

for counter = 1:iterations
    z2 = zeros(totalLength * 10 + 1, 1);
    z2(1:tf * 10 + 1) = z;
    
    % Step 2: Integrate system equations forward with specified
    % initial conditions x(t0) and control variable histories.
    % Record x, u, psi(x(tf))
    [Tx, X] = ode113(@(t, y) coupledOscillators(t, y, zt2, z2, 0.01), [0 totalLength], init);
    
    if (sum(isnan(X)) ~= 0)
        'broken'
        break;
    end
    
    Xf = interp1(Tx, X, tf);
    psi = zeros(5, 1);
    psi(1) = (Xf(1) - 92.1159);
    psi(2) = (Xf(2) + 9.6181);
    psi(3) = (Xf(3) + 5.1563);
    psi(4) = (Xf(4) - 0.8115);
    psi(5) = (Xf(5) - 6.4827);
    
    %   psi = (Xf(1) + Xf(2) + Xf(3) + Xf(4) + Xf(5)) - 25;
    %   psi = max(mean(X(Tx > 50, 1:5), 2)) - 25;
    lengthStorage(:, counter) = interp1(zt2, z2, zt3);
    
    figure (1);
    subplot(2, 2, 1); plot(zt2, -z2); xlabel('Time'); ylabel('Stimulus Current');
    subplot(2, 2, 3); plot(Tx, X(:, 1:5));
    
    subplot(2, 2, 2); plot(iTemp); xlabel('Iteration'); ylabel('L2-Norm');
    subplot(2, 2, 4); plot(dist); xlabel('Iteration'); ylabel('Error in Terminal Condition');
    
    drawnow;
    
    % Step 3: Determine n-vector p(t), and matrix R(t) by backward integration
    % of the influence equations using x(tf) obtained in step 2 to determine
    % boundary conditions
    pinit = [0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0];
    [Tp, p] = ode113(@(t, y) pInfluence(t, y, Tx, X), [tf 0], pinit);
    Rinit = [1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0; ...
        0 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0; 0 0 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0; ...
        0 0 0 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0; 0 0 0 0 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0]';
    [TR, R] = ode113(@(t, y) RInfluence(t, y, Tx, X), [tf 0], Rinit);
    
    % consolidating all the time stamps
    t1 = union(TR, zt);
    t  = union(Tp, t1);
    
    iz = interp1(zt, z, t);
    ip = interp1(Tp, p, t);
    iR = interp1(TR, R, t);
    
    % Step 4: Compute Ipp, Ijp, Ijj integrals
    Ipp = (1 / W) * trapz(t, iR(:, 1) .^ 2);
    Ijp = (1 / W) * trapz(t, (-ip(:, 1) + 2 * iz) .* (-iR(:, 1)));
    Ijj = (1 / W) * trapz(t, (-ip(:, 1) + 2 * iz) .* (-ip(:, 1) + 2 * iz));
    
    % Step 5: Choose values of dPsi, then determine v
    dPsi = -epsilon * psi;
    v = -inv(Ipp) * (dPsi + Ijp');
    
    % Step 6: Decide whether to continue
    iTemp(counter) = Ijj - Ijp / Ipp * Ijp';
    iTemp2(counter) = trapz(zt2, z2 .^ 2);
    dist(counter) = abs(psi(1));
    
    % Step 6: Improve estimate of z(t)
    dZ = -(1 / W) * (2 * iz - ip(:, 1) - iR(:, 1) * v(1));
    z = iz + dZ;
    % zt = t;
    
    zt = linspace(0, tf, tf * 10 + 1);
    za = interp1(t, z, zt);
    z = za;
    %    [counter iTemp(counter) * 1000 dist(counter)]
end

index = dist < 5;
if (sum(index) > 0)
    [~, i] = min(iTemp(index));
    z3 = lengthStorage(:, i);
end