qgpu_set_gpu_language(
  cuda_serial_shake_regression.cu
  ${PROJECT_SOURCE_DIR}/cuda/src/cuda_serial_shake.cu
)

add_executable(cuda_serial_shake_regression
  cuda_serial_shake_regression.cu
  ${PROJECT_SOURCE_DIR}/cuda/src/cuda_serial_shake.cu
)

target_include_directories(cuda_serial_shake_regression
  PRIVATE
    "${PROJECT_SOURCE_DIR}"
    "${CUDA_TOOLKIT_INCLUDE_DIR}"
    "${PROJECT_SOURCE_DIR}/cuda/include"
    "${PROJECT_SOURCE_DIR}/common/include"
    "${PROJECT_SOURCE_DIR}/cpu/include"
)

target_compile_options(cuda_serial_shake_regression
  PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>
    $<$<COMPILE_LANGUAGE:HIP>:-ffp-contract=off>
    $<$<AND:$<CONFIG:Release>,$<COMPILE_LANGUAGE:CUDA,HIP>>:-O3>
    $<$<AND:$<CONFIG:Debug>,$<COMPILE_LANGUAGE:CUDA>>:-G;-g>
    $<$<AND:$<CONFIG:Debug>,$<COMPILE_LANGUAGE:HIP>>:-g>
)

target_link_libraries(cuda_serial_shake_regression PRIVATE ${QGPU_GPU_RUNTIME})

if(QGPU_BACKEND STREQUAL "hip")
  target_compile_definitions(cuda_serial_shake_regression PRIVATE QGPU_BACKEND_HIP)
endif()

set_target_properties(cuda_serial_shake_regression PROPERTIES CUDA_SEPARABLE_COMPILATION ON)

add_test(NAME cuda_serial_shake_regression COMMAND cuda_serial_shake_regression)
set_tests_properties(cuda_serial_shake_regression PROPERTIES SKIP_RETURN_CODE 77)
