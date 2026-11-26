function result = uuvLocalNE(direction,coordinates,originLatLon)
% UUVLOCALNE  WGS84 latitude/longitude [deg] <-> local north/east [m].
% One row per point. Uses the ellipsoid surface as the common height datum.
% ne = uuvLocalNE('toNE',[lat lon],[lat0 lon0]);
% ll = uuvLocalNE('toLL',ne,[lat0 lon0]);
if ~isnumeric(coordinates) || ~isreal(coordinates) || size(coordinates,2)~=2 || ...
        any(~isfinite(coordinates(:))) || ~isnumeric(originLatLon) || ...
        ~isreal(originLatLon) || numel(originLatLon)~=2 || any(~isfinite(originLatLon(:))) || abs(originLatLon(1))>=90
    error('UuvNav:Frame','Use finite two-column coordinates and an origin away from the poles.');
end
a = 6378137; invf = 298.257223563; b = a*(1-1/invf);
e2 = 1-(b/a)^2;
p = originLatLon(1); l = originLatLon(2);
north = [-sind(p)*cosd(l),-sind(p)*sind(l),cosd(p)];
east = [-sind(l),cosd(l),0];
up = [cosd(p)*cosd(l),cosd(p)*sind(l),sind(p)];
reference = surfaceXYZ(p,l,a,e2);
if strcmpi(direction,'toNE')
    if any(abs(coordinates(:,1))>90), error('UuvNav:Frame','Latitude is outside +/-90 deg.'); end
    xyz = surfaceXYZ(coordinates(:,1),coordinates(:,2),a,e2);
    D = [1/a^2,1/a^2,1/b^2];
    if any((xyz.*D)*up.'<=0), error('UuvNav:Frame','Point is outside the local hemisphere.'); end
    result = (xyz-reference)*[north;east].';
elseif strcmpi(direction,'toLL')
    % Intersect a line parallel to local Up with the near ellipsoid surface.
    plane = reference+coordinates*[north;east];
    D = [1/a^2,1/a^2,1/b^2];
    qa = sum(up.^2.*D);
    qb = (plane.*D)*up.';
    qc = sum(plane.^2.*D,2)-1;
    disc = qb.^2-qa*qc;
    if any(disc<=0), error('UuvNav:Frame','N/E outside the local ellipsoid projection.'); end
    du = -qc./(qb+sqrt(disc));
    xyz = plane+du*up;
    result = [atan2d(xyz(:,3),(1-e2)*hypot(xyz(:,1),xyz(:,2))),atan2d(xyz(:,2),xyz(:,1))];
else
    error('UuvNav:Frame','direction must be toNE or toLL.');
end
end

function xyz = surfaceXYZ(lat,lon,a,e2)
rn = a./sqrt(1-e2*sind(lat).^2);
xyz = [rn.*cosd(lat).*cosd(lon),rn.*cosd(lat).*sind(lon),rn*(1-e2).*sind(lat)];
end
