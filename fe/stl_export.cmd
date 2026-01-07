// stl_export.cmd

// Handy script for making 3D print files from polyhedron datafiles.
// Measurements in mm for shapeways.

read "stl.cmd"
read "edge_tuber.cmd"

procedure stl_export(real the_size)  {
  local xsize,ysize,zsize,start_size,newb;

  // Scale to the desired size
  xsize := max(vertex,x)-min(vertex,x);
  ysize := max(vertex,y)-min(vertex,y);
  zsize := max(vertex,z)-min(vertex,z);
  start_size := maximum(xsize,maximum(ysize,zsize));
  set vertex __x the_size*__x/start_size;
  show_trans "eRrrdd";  // re-adjust graphics to new size

  // Do the tubing
  edge_tuber_sides := 6;
  edge_tuber_cap_zones := 2;
  edge_tuber_dual(0.5); // 1.0 mm diameter

  // Output the STL file
  quiet on; // so don't get "dissolved" messages in stl file
  stl >>> sprintf "%s_%dmm.stl",datafilename,the_size;
  quiet off;

  // Report estimated cost, based on "strong white plastic" material
  newb := new_body;
  set facet frontbody newb;
  printf "%40s Volume %6.2f cm^3, Shapeways cost $%5.2f.\n",datafilename,body[1].volume/1000,
      body[1].volume/1000*1.40 + 1.50 ;
}