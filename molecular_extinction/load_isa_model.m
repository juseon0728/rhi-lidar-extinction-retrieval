function isa_data = load_isa_model()
h = (0:100:2000)'; % m
T = 288.15 - 0.0065*h;
P = 101325 .* (T/288.15).^(9.80665*0.0289644/(8.314462*0.0065));
isa_data.height = h;
isa_data.temperature = T;
isa_data.pressure = P;
end
