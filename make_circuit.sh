python src/make_noisy_circuit.py --schedule lrc_z2z lrc_nz lrc_z2x --d 3,5,7,9,11,13 --noise_model SI1000_modular --N 1 2 5 10 20 50 100

python src/make_noisy_circuit.py --schedule haug bell_pair_z2z bell_pair_meas --d 3,5,7,9,11,13 --noise_model SI1000_modular --N 1 2 5 10 20 50 100

python src/make_noisy_circuit.py --schedule bell_pair_meas --rounds d/2 --d 3,5,7,9,11,13 --noise_model SI1000_modular --N 1 2 5 10 20 50 100
python src/make_noisy_circuit.py --schedule bell_pair_meas --tels --P 4 --rounds d/2 --d 3,5,7,9,11,13 --noise_model SI1000_modular --N 1 2 5 10 20 50 100
uv run src/make_noisy_circuit.py --surface genus2_star --schedule Z2Z_X2X zigzag \
    --L 5 --N 1 2 5 10 20 50 100

uv run src/make_noisy_circuit.py --surface genus3 --schedule Z2Z_X2X zigzag walking \
    --L 3 5 --N 1 2 5 10 20 50 100