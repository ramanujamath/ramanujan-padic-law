\\ Lemma lem:W2 (anomalous_series_draft.tex): Atkin-Lehner W2 on Apery's Hauptmodul w and Theta,
\\ and w(tau_z) = -7+4*sqrt(3) at tau_z = (1+i)/2 (series of (10,3,9) at -1/12).
\\ Identities to ~75 digits; delta uses a numerical derivative, so ~45 digits.
default(realprecision, 90);
et(t) = eta(t,1);
w(t) = (et(t)*et(6*t)/(et(2*t)*et(3*t)))^12;
Th(t) = (et(2*t)*et(3*t))^7/(et(t)*et(6*t))^5;
W2(t) = (2*t-1)/(6*t-2);
dl(t) = my(h=1e-25); my(wp=(w(t+h)-w(t-h))/(2*h), Tp=(Th(t+h)-Th(t-h))/(2*h)); w(t)/wp*(2/(t-conj(t)) + Tp/Th(t));
{foreach([0.13+0.71*I, -0.21+0.43*I, 0.4+0.9*I], t0,
  print("w(t)*w(W2 t) - 1 = ", abs(w(t0)*w(W2(t0))-1),
        "   Theta(W2 t)/(-(1/2)(6t-2)^2 w Theta) - 1 = ", abs(Th(W2(t0))/(-(6*t0-2)^2/2*w(t0)*Th(t0))-1),
        "   delta(W2 t)+1+delta(t) = ", abs(dl(W2(t0))+1+dl(t0))))};
print("w((1+i)/2) - (-7+4 sqrt 3) = ", abs(w((1+I)/2)-(-7+4*sqrt(3))));
