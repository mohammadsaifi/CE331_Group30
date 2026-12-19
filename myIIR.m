function y = myIIR(b, a, x)
%MYIIR Runs a general difference equation with a for-loop (initially at rest)
N = length(x);
y = zeros(size(x));
Nb = length(b);
Na = length(a);

for n = 1:N
    % Feedforward part (sum of b_k * x[n-k])
    acc = 0;
    for k = 0:Nb-1
        if (n - k) >= 1
            acc = acc + b(k + 1) * x(n - k);
        end
    end

    % Feedback part (subtract sum of a_k * y[n-k] for k >= 1)
    for k = 1:Na-1
        if (n - k) >= 1
            acc = acc - a(k + 1) * y(n - k);
        end
    end

    y(n) = acc / a(1);
end
end