function E=radial_field(m,phi,Vnormalized)
E.face=m.voltage_scale*[(Vnormalized-phi(1))/(m.r_cm(1)-m.r1_cm); ...
    -diff(phi)./diff(m.r_cm);phi(end)/(m.r2_cm-m.r_cm(end))];
E.cell=(E.face(1:end-1)+E.face(2:end))/2;
end
