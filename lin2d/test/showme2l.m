clear;
clf;

int=[];
intn=[];

%minval=0;
%maxval=2;

nx=20;
ny=20;

dumx=nx+1;
dumy=ny+1;
%
infile=input('result file prefix: ','s');
nfile=input('last file suffix number: ');
ifile=input('first file suffix number: ');
filestep=1;

for i=ifile:filestep:nfile,
   CheckNum=0;
   while CheckNum~=2
         if ifile<10,
            LoadName=[num2str(0) num2str(0) num2str(0) num2str(ifile)];
         elseif ifile<100,
            LoadName=[num2str(0) num2str(0) num2str(ifile)];
         elseif ifile<1000,
            LoadName=[num2str(0) num2str(ifile)];
         elseif ifile>999,
            LoadName=[num2str(ifile)];
         end
     CheckName=[infile LoadName];
     CheckNum=exist(CheckName);
   end


eval(['load mat' LoadName]);
eval(['conc= mat' LoadName ';']);
eval(['clear mat' LoadName ';']);

x=reshape(conc(:,2),dumx,dumy);
y=reshape(conc(:,3),dumx,dumy);
ux=reshape(conc(:,4),dumx,dumy);
uy=reshape(conc(:,5),dumx,dumy);
sr=reshape(conc(:,6),dumx,dumy);
np=reshape(conc(:,7),dumx,dumy);

figure(1)

% plot shear rate or pressure
%caxis([minval,maxval]);
%hold on;
pcolor(x,y,np);
shading interp;
hold on;
colorbar;
hold on;

% plot velocity
quiver(x,y,ux,uy);
hold on;

axis equal;
hold on;

eval(['print -djpeg -loose outp' LoadName '.jpg']);

% clear temporary storage
%clf;
%cla;

strifile=['File ' num2str(ifile) ' has been loaded'];
namefile=['Filename ' LoadName ' '];
disp(strifile)
ifile=ifile+filestep;

end
