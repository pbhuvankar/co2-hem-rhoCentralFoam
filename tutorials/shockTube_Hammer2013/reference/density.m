function rs = density(T)
  A = -0.0224;
  B = 6.8896;
  C = 1070.8;
  rs = (A*(T.*T)) + (B*T) + C;
end

