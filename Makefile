.PHONY: check test fmt lint labs structure math models docs site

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

# Formulas, and Markdown left as plain text in the built pages: after make site.
math:
	cd docs && node check-math.ts

# The boxes where the reader changes the values must give the same answers as the Rust models.
models:
	cargo build -q -p fdt-calc
	cd docs && node check-models.ts

# The documentation website (docs/): live at http://localhost:5173, or built into docs/dist/.
docs:
	cd docs && npm install --silent && npm run dev

site:
	cd docs && npm install --silent && npm run build
