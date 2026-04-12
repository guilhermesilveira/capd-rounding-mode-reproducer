CXX ?= clang++
CAPD_DIR ?= ../capd
CAPD_CONFIG ?= $(CAPD_DIR)/build/bin/capd-config
BUILD_DIR := build
RESULTS_DIR := results/generated

ROUNDING_SCAN_BIN := $(BUILD_DIR)/rounding_scan
MONOLITHIC_PROBE_BIN := $(BUILD_DIR)/monolithic_probe

.PHONY: doctor run clean reproduce

run: doctor $(ROUNDING_SCAN_BIN) $(MONOLITHIC_PROBE_BIN)
	@mkdir -p $(RESULTS_DIR)
	$(ROUNDING_SCAN_BIN) --mode nearest fixtures/minimal_singleton.tsv $(RESULTS_DIR)/singleton_nearest.tsv
	$(ROUNDING_SCAN_BIN) --mode upward fixtures/minimal_singleton.tsv $(RESULTS_DIR)/singleton_upward.tsv
	$(MONOLITHIC_PROBE_BIN) fixtures/minimal_pair.tsv $(RESULTS_DIR)/minimal_pair_base.tsv
	$(MONOLITHIC_PROBE_BIN) --reset-nearest-before-row fixtures/minimal_pair.tsv $(RESULTS_DIR)/minimal_pair_reset.tsv

reproduce: run

clean:
	rm -rf $(BUILD_DIR) $(RESULTS_DIR)

doctor:
	@test -f fixtures/minimal_singleton.tsv || (echo "Missing fixtures/minimal_singleton.tsv" && exit 1)
	@test -f fixtures/minimal_pair.tsv || (echo "Missing fixtures/minimal_pair.tsv" && exit 1)
	@test -x "$(CAPD_CONFIG)" || (echo "Missing CAPD config: $(CAPD_CONFIG)" && exit 1)
	@echo "CAPD_CONFIG=$(CAPD_CONFIG)"

$(ROUNDING_SCAN_BIN): src/rounding_scan.cpp
	@mkdir -p $(BUILD_DIR)
	$(CXX) -O2 -std=c++17 -frounding-math $< -o $@

$(MONOLITHIC_PROBE_BIN): src/monolithic_probe.cpp
	@mkdir -p $(BUILD_DIR)
	$(CXX) -O2 -std=c++17 -frounding-math $$($(CAPD_CONFIG) --cflags) $< -o $@ $$($(CAPD_CONFIG) --libs)
