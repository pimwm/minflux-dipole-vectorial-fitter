% This m-file is for calculating the 2D excitation vector PSF for a 
% doughnut spot in MINFLUX based localization.
%
% copyright Sjoerd Stallinga, TU Delft, 2025

close all
clear all

%%
% run for different aberrations and free dipole orientations

% set parameters
parameters = set_parameters;

allruns_names = {'aberration free','astigmatism','coma','spherical aberration'};

allPSFs = zeros(parameters.Mx,parameters.My,numel(allruns_names));

for jrun = 1:numel(allruns_names)
  aberration_case = allruns_names{jrun};
  switch aberration_case
    case 'aberration free'
      parameters.aberrations = [2,0,0.0];
    case 'defocus'
      parameters.aberrations = [2,0,0.036];
    case 'astigmatism'
      parameters.aberrations = [2,-2,0.036];
    case 'coma'
      parameters.aberrations = [3,1,0.036];
    case 'spherical aberration'
      parameters.aberrations = [4,0,0.036];
  end
  parameters.aberrations(:,3) =  parameters.aberrations(:,3)*parameters.lambda;

  % calculate pupil matrix
  [XPupil,YPupil,wavevector,wavevectorzmed,Waberration,PupilMatrix] = get_pupil_matrix(parameters);
  
  % calculate field matrix
  [XImage,YImage,ZImage,FieldMatrix] = get_field_matrix(PupilMatrix,wavevector,wavevectorzmed,parameters);

  % calculation of (fixed or free dipole) PSF for the focal stack
  PSF = get_psf(FieldMatrix,parameters);

  % normalization
  normfac = sum(PSF(:));
  PSF = PSF/normfac;
  allPSFs(:,:,jrun) = PSF;

  % fit free dipole PSF with Gaussian doughnut
  switch aberration_case
    case 'aberration free'
      PSFnorm = max(PSF(:)); % 1.2062e-3 for nominal setting
      xylin = XImage(:,1);
      ncenter = floor(parameters.Mx/2)+1;
      PSFlin = PSF(:,ncenter);
      
      myfittype = fittype(@(sigfac,amplitude,xylin)get_Gaussian_doughnut(xylin,sigfac,amplitude),...
          dependent="PSFlin",independent="xylin",coefficients=["sigfac" "amplitude"]);
      myfitoptions = fitoptions('Method', 'NonlinearLeastSquares',...
                    'Start',[0.28*parameters.lambda/parameters.NA 0.9],...
                    'Upper',[0.35*parameters.lambda/parameters.NA 10.0],...
                    'Lower',[0.15*parameters.lambda/parameters.NA 0.1]);
      gaussfit = fit(xylin,PSFlin,myfittype,myfitoptions);
      
      sigfac = gaussfit.sigfac;
      sigcoef = sigfac*parameters.NA/parameters.lambda;
      amplitude = gaussfit.amplitude;
      PSF_Gauss = get_Gaussian_doughnut(xylin,sigfac,amplitude);
  end

end

% %%
% % make plots: horizontal 2x4 layout
% 
% ffig = figure;
% ffig.Position = [200 200 1500 750]; 
% ttile = tiledlayout(2,4);
% ttile.TileSpacing = 'compact';
% ttile.Padding = 'compact';
% 
% for jrun = 1:numel(allruns_names)
%   aberration_case = allruns_names{jrun};
%   PSF = allPSFs(:,:,jrun);
% 
%   nexttile(jrun)
%   imagesc(xylin,xylin,PSF/PSFnorm);
%   clim([0 1.3])
%   % title('PSF');
%   axis square
%   axis tight
%   shading flat
%   % axis off
%   xlabel('x [nm]')
%   xlim([-parameters.xrange,parameters.xrange]);
%   ylim([-parameters.yrange,parameters.yrange]);
%   switch aberration_case
%     case 'aberration free'
%       title('no aberrations')
%       ylabel('y [nm]')
%       text(-850,-850,'a','Color','white','FontSize',18)
%     case 'astigmatism'
%       title('A_{2-2} = 36 m\lambda')
%       text(-850,-850,'b','Color','white','FontSize',18)
%     case 'coma'
%       title('A_{31} = 36 m\lambda')
%       text(-850,-850,'c','Color','white','FontSize',18)
%     case 'spherical aberration'
%       colorbar
%       title('A_{40} = 36 m\lambda')
%       text(-850,-850,'d','Color','white','FontSize',18)
%   end
%   set(gca,'FontSize',14)
% 
% 
%   nexttile(jrun+numel(allruns_names))
%   box on
%   hold on
%   plot(xylin,PSF(ncenter,:)/PSFnorm,'b','Linewidth',2)
%   plot(xylin,PSF(:,ncenter)/PSFnorm,'r','Linewidth',2)
%   switch aberration_case
%     case 'aberration free'
%       plot(xylin,PSF_Gauss/PSFnorm,'k','Linewidth',1)
%       lleg = legend('x','y','Gaussian');
%       lleg.Location = 'NorthOutside';
%       lleg.Orientation = 'horizontal';
%       lleg.FontSize = 14;
%       ylabel('normalized intensity')
%       ylim([0 1.201]);
%       yticks([0 0.2 0.4 0.6 0.8 1.0 1.2])
%       text(-850,1.1,'e','Color','black','FontSize',18)
%     case 'astigmatism'
%       ylim([0 1.401]);
%       yticks([0 0.2 0.4 0.6 0.8 1.0 1.2 1.4])
%       text(-850,1.28,'f','Color','black','FontSize',18)
%     case 'coma'
%       ylim([0 1.201]);
%       yticks([0 0.2 0.4 0.6 0.8 1.0 1.2])
%       text(-850,1.1,'g','Color','black','FontSize',18)
%     case 'spherical aberration'
%       ylim([0 1.001]);
%       yticks([0 0.2 0.4 0.6 0.8 1.0])
%       text(-850,0.92,'h','Color','black','FontSize',18)
%   end
%   set(gca,'FontSize',14)
%   xlabel('position [nm]')
% 
% end
% 
% saveas(ffig,'vector_doughnut_free.png')

%%
% make plots: vertical 4x2 layout

ffig = figure;
ffig.Position = [200 50 700 900]; 
ttile = tiledlayout(4,2);
% ffig.Position = [200 50 700 250]; 
% ttile = tiledlayout(1,2);
ttile.TileSpacing = 'compact';
ttile.Padding = 'compact';

for jrun = 1:numel(allruns_names)
  aberration_case = allruns_names{jrun};
  PSF = allPSFs(:,:,jrun);
  
  nexttile(2*jrun-1)
  imagesc(xylin,xylin,PSF/PSFnorm);
  % clim([0 1.3])
  % title('PSF');
  axis square
  axis tight
  shading flat
  % axis off
  ylabel('y [nm]')
  xlim([-parameters.xrange,parameters.xrange]);
  ylim([-parameters.yrange,parameters.yrange]);
  switch aberration_case
    case 'aberration free'
      colorbar
      text(-850,-850,'a','Color','white','FontSize',16)
      ttex = text(-1900,0,'no aberrations','Color','black','FontSize',14,'HorizontalAlignment','center');
      ttex.FontWeight = 'bold';
      ttex.Rotation = 90;
    % case 'defocus'
    %   colorbar
    %   text(-850,-850,'c','Color','white','FontSize',16)
    %   ttex = text(-1900,0,'A_{20} = 36 m\lambda','Color','black','FontSize',14,'HorizontalAlignment','center');
    %   ttex.FontWeight = 'bold';
    %   ttex.Rotation = 90;
      xlabel('x [nm]')
    case 'astigmatism'
      colorbar
      text(-850,-850,'c','Color','white','FontSize',16)
      ttex = text(-1900,0,'A_{2-2} = 36 m\lambda','Color','black','FontSize',14,'HorizontalAlignment','center');
      ttex.FontWeight = 'bold';
      ttex.Rotation = 90;
    case 'coma'
      colorbar
      text(-850,-850,'e','Color','white','FontSize',16)
      ttex = text(-1900,0,'A_{31} = 36 m\lambda','Color','black','FontSize',14,'HorizontalAlignment','center');
      ttex.FontWeight = 'bold';
      ttex.Rotation = 90;
    case 'spherical aberration'
      colorbar
      text(-850,-850,'g','Color','white','FontSize',16)
      ttex = text(-1900,0,'A_{40} = 36 m\lambda','Color','black','FontSize',14,'HorizontalAlignment','center');
      ttex.FontWeight = 'bold';
      ttex.Rotation = 90;
      xlabel('x [nm]')
  end
  set(gca,'FontSize',12)
    
  nexttile(2*jrun)
  box on
  hold on
  plot(xylin,PSF(ncenter,:)/PSFnorm,'b','Linewidth',2)
  plot(xylin,PSF(:,ncenter)/PSFnorm,'r','Linewidth',2)
  switch aberration_case
    case 'aberration free'
      plot(xylin,PSF_Gauss/PSFnorm,'--k','Linewidth',2)
      lleg = legend('x','y','Gaussian');
      lleg.Location = 'NorthOutside';
      lleg.Orientation = 'horizontal';
      lleg.FontSize = 12;
      lleg.FontSize = 12;
      ylim([0 1.201]);
      yticks([0 0.4 0.8 1.2])
      text(-850,1.1,'b','Color','black','FontSize',16)
    % case 'defocus'
    %   plot(xylin,PSF_Gauss/PSFnorm,'k','Linewidth',1)
    %   ylim([0 1.501]);
    %   yticks([0 0.4 0.8 1.2])
    %   text(-850,1.28,'d','Color','black','FontSize',16)
    case 'astigmatism'
      ylim([0 1.501]);
      yticks([0 0.5 1.0 1.5])
      text(-850,1.28,'d','Color','black','FontSize',16)
    case 'coma'
      ylim([0 1.201]);
      yticks([0 0.4 0.8 1.2])
      text(-850,1.1,'f','Color','black','FontSize',16)
    case 'spherical aberration'
      ylim([0 1.001]);
      yticks([0 0.5 1.0])
      text(-850,0.92,'h','Color','black','FontSize',16)
      xlabel('position [nm]')
  end
  set(gca,'FontSize',12)
  ylabel('normalized intensity')

end

% saveas(ffig,'vector_doughnut_free.png')

%%
% run for different fixed dipole orientations

% set parameters
parameters = set_parameters;

allruns_names = {'lateral','tilted','axial'};
parameters.aberrations = [2,0,0.0];
parameters.aberrations(:,3) =  parameters.aberrations(:,3)*parameters.lambda;
parameters.dipoletype = 'fixed';

allPSFs = zeros(parameters.Mx,parameters.My,numel(allruns_names));

for jrun = 1:numel(allruns_names)
  aberration_case = allruns_names{jrun};
  switch aberration_case
    case 'lateral'
      parameters.pola = 90.0*pi/180;
      parameters.azim = 90.0*pi/180;
    case 'tilted'
      parameters.pola = 45.0*pi/180;
      parameters.azim = 90.0*pi/180;
    case 'axial'
      parameters.pola = 0.0*pi/180;
      parameters.azim = 90.0*pi/180;
  end
  parameters.aberrations(:,3) =  parameters.aberrations(:,3)*parameters.lambda;

  % calculate pupil matrix
  [XPupil,YPupil,wavevector,wavevectorzmed,Waberration,PupilMatrix] = get_pupil_matrix(parameters);

  % calculate field matrix for focal stack
  [XImage,YImage,ZImage,FieldMatrix] = get_field_matrix(PupilMatrix,wavevector,wavevectorzmed,parameters);

  % calculation of (fixed or free dipole) PSF for the focal stack
  PSF = get_psf(FieldMatrix,parameters);

  % normalization
  normfac = sum(PSF(:));
  PSF = PSF/normfac;
  allPSFs(:,:,jrun) = PSF;
end

%%
% make plots: vertical 4x2 layout

ffig = figure;
ffig.Position = [200 50 800 800]; 
ttile = tiledlayout(3,2);
ttile.TileSpacing = 'compact';
ttile.Padding = 'compact';

for jrun = 1:numel(allruns_names)
  aberration_case = allruns_names{jrun};
  PSF = allPSFs(:,:,jrun);

  nexttile(2*jrun-1)
  imagesc(xylin,xylin,PSF/PSFnorm);
  % clim([0 1.3])
  % title('PSF');
  axis square
  axis tight
  shading flat
  % axis off
  ylabel('y [nm]')
  xlim([-parameters.xrange,parameters.xrange]);
  ylim([-parameters.yrange,parameters.yrange]);
  switch aberration_case
    case 'lateral'
      colorbar
      text(-850,-850,'a','Color','white','FontSize',16)
      ttex = text(-1800,0,'lateral dipole','Color','black','FontSize',14,'HorizontalAlignment','center');
      ttex.FontWeight = 'bold';
      ttex.Rotation = 90;
    case 'tilted'
      colorbar
      text(-850,-850,'c','Color','white','FontSize',16)
      ttex = text(-1900,0,'tilted dipole','Color','black','FontSize',14,'HorizontalAlignment','center');
      ttex.FontWeight = 'bold';
      ttex.Rotation = 90;
    case 'axial'
      colorbar
      text(-850,-850,'e','Color','white','FontSize',16)
      ttex = text(-1900,0,'axial dipole','Color','black','FontSize',14,'HorizontalAlignment','center');
      ttex.FontWeight = 'bold';
      ttex.Rotation = 90;
      xlabel('x [nm]')
  end
  set(gca,'FontSize',12)
    
  nexttile(2*jrun)
  box on
  hold on
  plot(xylin,PSF(ncenter,:)/PSFnorm,'b','Linewidth',2)
  plot(xylin,PSF(:,ncenter)/PSFnorm,'r','Linewidth',2)
  switch aberration_case
    case 'lateral'
      plot(xylin,PSF_Gauss/PSFnorm,'k','Linewidth',2)
      lleg = legend('x','y','Gaussian');
      % lleg = legend('x','y');
      lleg.Location = 'NorthOutside';
      lleg.Orientation = 'horizontal';
      lleg.FontSize = 12;
      lleg.FontSize = 12;
      ylim([0 1.501]);
      yticks([0 0.5 1.0 1.5])
      text(-850,1.38,'b','Color','black','FontSize',16)
    case 'tilted'
      plot(xylin,PSF_Gauss/PSFnorm,'k','Linewidth',2)
      ylim([0 1.601]);
      yticks([0 0.5 1.0 1.5])
      text(-850,1.47,'d','Color','black','FontSize',16)
    case 'axial'
      plot(xylin,PSF_Gauss/PSFnorm,'k','Linewidth',2)
      ylim([0 1.001]);
      yticks([0 0.5 1.0])
      text(-850,0.92,'f','Color','black','FontSize',16)
      xlabel('position [nm]')
  end
  set(gca,'FontSize',12)
  ylabel('normalized intensity')

end

% saveas(ffig,'vector_doughnut_fixed.png')

%%

function PSF_Gauss = get_Gaussian_doughnut(xylin,sigfac,amplitude)

deltax = xylin(2)-xylin(1);
Ns = length(xylin);
rrnorm = xylin.^2/2/sigfac^2;
PSF_Gauss = (deltax^2/(2*pi*sigfac^2))*rrnorm.*exp(-rrnorm);
normfac = 1;
PSF_Gauss = amplitude*PSF_Gauss/normfac;

end


