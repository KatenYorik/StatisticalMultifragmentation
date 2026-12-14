set(SMM_TESTS breakup temperature chain_balance)
if(SMM_GEANT4_DECAY)
  list(APPEND SMM_TESTS decay)
endif()

foreach(name IN LISTS SMM_TESTS)
  add_executable(test_${name} test_${name}.cpp)
  target_link_libraries(test_${name} PRIVATE smm::StatisticalMultifragmentation)
  smm_set_warnings(test_${name})
  add_test(NAME ${name} COMMAND test_${name})
endforeach()

set_tests_properties(chain_balance PROPERTIES TIMEOUT 600)
