function [PSF,PSF_derivatives] = get_vecpsf_derivatives(X,Y,pola,azim,parameters)
% This function computes the Vectorial doughnut PSF and its derivatives 
% w.r.t. the relative position of the doughnut center compared to the 
% emitter position.
%
% copyright Pim Meekel, TU Delft, 2026

alpha = parameters.alpha;
beta = parameters.beta;

% Force X and Y to column vectors so the output is length(X)-by-1.
xemit = reshape(X,1,1,[]);
yemit = reshape(Y,1,1,[]);
zemit = 0;
Npos = numel(X);

% calculate pupil matrix (use cached version if available)
if isfield(parameters, 'PupilMatrix')
    PupilMatrix = parameters.PupilMatrix;
    wavevector  = parameters.wavevector;
else
    [~,~,wavevector,~,~,PupilMatrix] = get_pupil_matrix(parameters);
end

% dipole vector
dipor = zeros(1,3);
dipor(1) = sin(pola)*cos(azim);
dipor(2) = sin(pola)*sin(azim);
dipor(3) = cos(pola);

% entrance polarization vector
polpupil = zeros(1,2);
polpupil(1) = cos(alpha)*exp(1i*beta);
polpupil(2) = sin(alpha)*exp(-1i*beta);

% phase contribution due to position of the emitter
Wpos = xemit.*wavevector{1} + yemit.*wavevector{2} + zemit.*wavevector{3};
PositionPhaseMask = exp(-1i*Wpos);

dEdx_PositionPhaseMask = -1i * wavevector{1} .* exp(-1i*Wpos);
dEdy_PositionPhaseMask = -1i * wavevector{2} .* exp(-1i*Wpos);

% compute field matrix elements
FieldMatrix0 = zeros(Npos,2,3);
dEdx_FieldMatrix0 = zeros(Npos,2,3);
dEdy_FieldMatrix0 = zeros(Npos,2,3);

for itel = 1:2
for jtel = 1:3
    pupmatpos = PositionPhaseMask .* PupilMatrix{itel,jtel};
    FieldMatrix0(:,itel,jtel) = squeeze(sum(pupmatpos,[1 2]));

    dEdx_pupmatpos = dEdx_PositionPhaseMask .* PupilMatrix{itel,jtel};
    dEdx_FieldMatrix0(:,itel,jtel) = squeeze(sum(dEdx_pupmatpos,[1 2]));

    dEdy_pupmatpos = dEdy_PositionPhaseMask .* PupilMatrix{itel,jtel};
    dEdy_FieldMatrix0(:,itel,jtel) = squeeze(sum(dEdy_pupmatpos,[1 2]));
end
end

% normalization field matrix elements
Npupil = parameters.Npupil;
Mimage = parameters.Mx;
Lczt = Npupil+Mimage-1;
FieldMatrix0 = 4*FieldMatrix0/Lczt^2/Npupil^2; % !! double check !!

dEdx_FieldMatrix0 = 4*dEdx_FieldMatrix0/Lczt^2/Npupil^2; % !! double check !!
dEdy_FieldMatrix0 = 4*dEdy_FieldMatrix0/Lczt^2/Npupil^2; % !! double check !!

% calculation of electric field components
Ex = polpupil(1)*FieldMatrix0(:,1,1) + polpupil(2)*FieldMatrix0(:,2,1);
Ey = polpupil(1)*FieldMatrix0(:,1,2) + polpupil(2)*FieldMatrix0(:,2,2); 
Ez = polpupil(1)*FieldMatrix0(:,1,3) + polpupil(2)*FieldMatrix0(:,2,3); 

dEdx_x = polpupil(1)*dEdx_FieldMatrix0(:,1,1) + polpupil(2)*dEdx_FieldMatrix0(:,2,1);
dEdx_y = polpupil(1)*dEdx_FieldMatrix0(:,1,2) + polpupil(2)*dEdx_FieldMatrix0(:,2,2); 
dEdx_z = polpupil(1)*dEdx_FieldMatrix0(:,1,3) + polpupil(2)*dEdx_FieldMatrix0(:,2,3); 

dEdy_x = polpupil(1)*dEdy_FieldMatrix0(:,1,1) + polpupil(2)*dEdy_FieldMatrix0(:,2,1);
dEdy_y = polpupil(1)*dEdy_FieldMatrix0(:,1,2) + polpupil(2)*dEdy_FieldMatrix0(:,2,2); 
dEdy_z = polpupil(1)*dEdy_FieldMatrix0(:,1,3) + polpupil(2)*dEdy_FieldMatrix0(:,2,3); 

% Calculate dd/dpola and dd/dazim
DdDpola = [cos(pola)*cos(azim), cos(pola)*sin(azim), -sin(pola)];
DdDazim = [-sin(pola)*sin(azim), sin(pola)*cos(azim), 0];

% calculation of expected photon count for fixed absorption dipole 
Ec = dipor(1)*Ex + dipor(2)*Ey + dipor(3)*Ez;
PSF = abs(Ec).^2;

dEdx_times_d = dipor(1)*dEdx_x + dipor(2)*dEdx_y + dipor(3)*dEdx_z;
dEdy_times_d = dipor(1)*dEdy_x + dipor(2)*dEdy_y + dipor(3)*dEdy_z;

E_times_dpola = DdDpola(1)*Ex + DdDpola(2)*Ey + DdDpola(3)*Ez;
E_times_dazim = DdDazim(1)*Ex + DdDazim(2)*Ey + DdDazim(3)*Ez;

PSF_derivatives = zeros(Npos,4);
PSF_derivatives(:,1) = 2*real(conj(Ec) .* dEdx_times_d); % To x0
PSF_derivatives(:,2) = 2*real(conj(Ec) .* dEdy_times_d); % To y0
PSF_derivatives(:,3) = 2*real(conj(Ec) .* E_times_dpola); % To pola
PSF_derivatives(:,4) = 2*real(conj(Ec) .* E_times_dazim); % To azim

end