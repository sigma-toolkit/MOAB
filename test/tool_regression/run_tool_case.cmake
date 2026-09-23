# run_tool_case.cmake -- one regression case for a MOAB command-line tool.
#
#   cmake -DNAME=<case> -DWORKDIR=<dir> -DDIGEST=<mesh_digest exe>
#         -DCOMMAND=<tool;arg;arg...>           the tool invocation, run in WORKDIR
#         -DOUTPUTS=<file;file...>              files it must produce (relative to WORKDIR)
#         -DGOLDS=<file;file...>                one gold digest per output (absolute paths)
#         [-DDIGEST_ARGS=<arg;arg...>]          mesh_digest options for the outputs
#         [-DSAME_AS=<input mesh>]              output 1 must describe the same mesh as this file
#         [-DSAME_AS_ARGS=<arg;arg...>]         mesh_digest options for that comparison
#         [-DPARTS=<n>]                         every output must be a valid n-part partition
#         -P run_tool_case.cmake
#
# The gold comparison is byte-for-byte on the digests. To create or refresh golds after an
# intended change, run the cases with MOAB_UPDATE_GOLDS=1 in the environment and review the
# diff of test/tool_regression/golds/ before committing it:
#
#   MOAB_UPDATE_GOLDS=1 ctest -L tool_regression
#
# SAME_AS and PARTS need no gold: they hold even for a case whose gold does not exist yet.

foreach( _v NAME WORKDIR DIGEST COMMAND OUTPUTS GOLDS )
  if( NOT DEFINED ${_v} )
    message( FATAL_ERROR "run_tool_case.cmake: ${_v} is required" )
  endif()
endforeach()
set( _update FALSE )
if( "$ENV{MOAB_UPDATE_GOLDS}" STREQUAL "1" )
  set( _update TRUE )
endif()

file( REMOVE_RECURSE "${WORKDIR}" )
file( MAKE_DIRECTORY "${WORKDIR}" )

# --- 1. the tool itself ------------------------------------------------------------------
execute_process( COMMAND ${COMMAND}
                 WORKING_DIRECTORY "${WORKDIR}"
                 RESULT_VARIABLE _rc
                 OUTPUT_VARIABLE _out
                 ERROR_VARIABLE _out )
file( WRITE "${WORKDIR}/tool.log" "${_out}" )
if( NOT _rc EQUAL 0 )
  message( FATAL_ERROR "${NAME}: tool exited with ${_rc}\n${_out}" )
endif()
# Core::write_file falls back to the HDF5 writer when the one the extension names fails, and
# then reports success; the file is HDF5 whatever it is called. Never acceptable in a test.
if( _out MATCHES "Using default writer" )
  message( FATAL_ERROR "${NAME}: the writer for the requested format failed and the output was "
                       "written by the default (HDF5) writer instead:\n${_out}" )
endif()

# Run mesh_digest; the digest text is returned in <outvar>.
function( _digest mesh args outfile )
  execute_process( COMMAND "${DIGEST}" ${args} "${mesh}" "${outfile}"
                   WORKING_DIRECTORY "${WORKDIR}"
                   RESULT_VARIABLE _drc
                   ERROR_VARIABLE _derr )
  if( NOT _drc EQUAL 0 )
    message( FATAL_ERROR "${NAME}: mesh_digest failed on ${mesh} (${_drc})\n${_derr}" )
  endif()
endfunction()

# First lines where two digests differ, for the failure message.
function( _first_diff a b outvar )
  file( STRINGS "${a}" _la )
  file( STRINGS "${b}" _lb )
  list( LENGTH _la _na )
  list( LENGTH _lb _nb )
  set( _msg "  ${a}: ${_na} lines\n  ${b}: ${_nb} lines\n" )
  set( _shown 0 )
  set( _i 0 )
  while( _i LESS _na AND _i LESS _nb AND _shown LESS 3 )
    list( GET _la ${_i} _x )
    list( GET _lb ${_i} _y )
    if( NOT "${_x}" STREQUAL "${_y}" )
      math( EXPR _ln "${_i} + 1" )
      string( SUBSTRING "${_x}" 0 160 _x )
      string( SUBSTRING "${_y}" 0 160 _y )
      string( APPEND _msg "  line ${_ln}:\n    expected: ${_x}\n    got:      ${_y}\n" )
      math( EXPR _shown "${_shown} + 1" )
    endif()
    math( EXPR _i "${_i} + 1" )
  endwhile()
  set( ${outvar} "${_msg}" PARENT_SCOPE )
endfunction()

list( LENGTH OUTPUTS _nout )
list( LENGTH GOLDS _ngold )
if( NOT _nout EQUAL _ngold )
  message( FATAL_ERROR "${NAME}: ${_nout} outputs but ${_ngold} golds" )
endif()

set( _failures "" )
set( _missing "" )
math( EXPR _last "${_nout} - 1" )
foreach( _k RANGE ${_last} )
  list( GET OUTPUTS ${_k} _o )
  list( GET GOLDS ${_k} _g )
  if( NOT EXISTS "${WORKDIR}/${_o}" )
    message( FATAL_ERROR "${NAME}: the tool did not produce ${_o}" )
  endif()
  set( _d "${WORKDIR}/${_o}.digest" )
  _digest( "${_o}" "${DIGEST_ARGS}" "${_d}" )

  # --- 2. partition validity, gold-free ----------------------------------------------------
  if( DEFINED PARTS )
    file( STRINGS "${_d}" _plines REGEX "^S PARALLEL_PARTITION " )
    list( LENGTH _plines _np )
    if( NOT _np EQUAL PARTS )
      string( APPEND _failures "  ${_o}: ${_np} PARALLEL_PARTITION sets, expected ${PARTS}\n" )
    endif()
    set( _seen "" )
    set( _total 0 )
    foreach( _pl ${_plines} )
      string( REPLACE " " ";" _f "${_pl}" )
      list( GET _f 3 _cnt )
      if( _cnt EQUAL 0 )
        string( APPEND _failures "  ${_o}: an empty part\n" )
      endif()
      math( EXPR _total "${_total} + ${_cnt}" )
      list( SUBLIST _f 4 -1 _keys )
      list( APPEND _seen ${_keys} )
    endforeach()
    file( STRINGS "${_d}" _elines REGEX "^E " )
    list( LENGTH _elines _ne )
    list( LENGTH _seen _ns )
    list( REMOVE_DUPLICATES _seen )
    list( LENGTH _seen _nsu )
    if( NOT _total EQUAL _ne OR NOT _nsu EQUAL _ns )
      string( APPEND _failures "  ${_o}: parts hold ${_total} element entries (${_nsu} distinct) "
                               "for ${_ne} elements -- not every element in exactly one part\n" )
    endif()
  endif()

  # --- 3. the gold -------------------------------------------------------------------------
  if( _update )
    get_filename_component( _gdir "${_g}" DIRECTORY )
    file( MAKE_DIRECTORY "${_gdir}" )
    file( COPY_FILE "${_d}" "${_g}" )
    message( STATUS "${NAME}: wrote gold ${_g}" )
  elseif( NOT EXISTS "${_g}" )
    list( APPEND _missing "${_g}" )
  else()
    execute_process( COMMAND "${CMAKE_COMMAND}" -E compare_files "${_g}" "${_d}" RESULT_VARIABLE _crc )
    if( NOT _crc EQUAL 0 )
      _first_diff( "${_g}" "${_d}" _why )
      string( APPEND _failures "  ${_o} differs from its gold:\n${_why}" )
    endif()
  endif()
endforeach()

# --- 4. lossless round trip, gold-free -----------------------------------------------------
if( DEFINED SAME_AS )
  list( GET OUTPUTS 0 _o )
  _digest( "${SAME_AS}" "${SAME_AS_ARGS}" "${WORKDIR}/input.same.digest" )
  _digest( "${_o}" "${SAME_AS_ARGS}" "${WORKDIR}/output.same.digest" )
  execute_process( COMMAND "${CMAKE_COMMAND}" -E compare_files "${WORKDIR}/input.same.digest"
                           "${WORKDIR}/output.same.digest" RESULT_VARIABLE _crc )
  if( NOT _crc EQUAL 0 )
    _first_diff( "${WORKDIR}/input.same.digest" "${WORKDIR}/output.same.digest" _why )
    string( APPEND _failures "  ${_o} does not describe the same mesh as ${SAME_AS}:\n${_why}" )
  endif()
endif()

if( _failures )
  message( FATAL_ERROR "${NAME}: FAILED\n${_failures}" )
endif()
if( _missing )
  string( REPLACE ";" "\n  " _m "${_missing}" )
  message( FATAL_ERROR "${NAME}: no gold yet for\n  ${_m}\n"
                       "Create it with MOAB_UPDATE_GOLDS=1 ctest -R ${NAME}, review, and commit." )
endif()
message( STATUS "${NAME}: passed" )
