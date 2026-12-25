.PHONY: check test fmt lint labs structure math docs site

check: fmt lint test structure

fmt:
	cargo fmt --all

lint:
	cargo clippy --workspace --all-targets -- -D warnings

test:
	cargo test --workspace --all-targets

# Run every lab once, in course order.
labs:
	@for l in arp-spoof switching aloha learning-switch dcf wlan-path coding arq cell-planning fourier ber-awgn erlang queue-sim; do \
		echo "== fdt-$$l"; cargo run -q --release -p fdt-lab-$$l || exit 1; done

structure:
	python3 scripts/check_structure.py

# Needs docs/node_modules (make site once).
math:
	cd docs && node check-math.ts

# The documentation website (docs/): live at http://localhost:5173, or built into docs/dist/.
docs:
	cd docs && npm install --silent && npm run dev

site:
	cd docs && npm install --silent && npm run build
