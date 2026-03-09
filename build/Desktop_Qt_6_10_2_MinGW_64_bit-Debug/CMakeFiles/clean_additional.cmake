# Additional clean files
cmake_minimum_required(VERSION 3.16)

if("${CONFIG}" STREQUAL "" OR "${CONFIG}" STREQUAL "Debug")
  file(REMOVE_RECURSE
  "CMakeFiles\\rmp_software_autogen.dir\\AutogenUsed.txt"
  "CMakeFiles\\rmp_software_autogen.dir\\ParseCache.txt"
  "rmp_software_autogen"
  )
endif()
