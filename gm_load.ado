*! gm_load 0.6.0 01jan2027
program define gm_load
    version 16.0
    // Compile the Mata engine once per session, or again after an update.
    capture mata: st_local("loaded", strofreal(gm_engine_version()))
    if !_rc & "`loaded'" == "600" exit
    capture mata: mata drop gm_*()
    quietly findfile gm_engine.mata
    run `"`r(fn)'"'
end
