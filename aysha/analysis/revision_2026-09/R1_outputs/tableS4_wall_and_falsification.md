| Rear / front extrapolation | Pooled exponent | Regression SE | Lower-root runs | Runs with a second root |
| -------------------------- | ---------------:| -------------:| ---------------:| ----------------------- |
| const / const              | +0.3408         | 0.0404        | 15              | None                    |
| const / linear             | +0.3429         | 0.0408        | 15              | None                    |
| half / const               | +0.3307         | 0.0409        | 15              | None                    |
| half / linear              | +0.3329         | 0.0413        | 15              | None                    |
| linear / const             | +0.3194         | 0.0416        | 15              | E71, E75, E76, E80, E81 |
| linear / linear            | +0.3217         | 0.0420        | 15              | E71, E75, E76, E80, E81 |

| Family         | nodes | RMS residual [K] | max abs [K] | $r$ vs $\ln Re$ | slope [K per e-fold] |
| -------------- | -----:| ----------------:| -----------:| ---------------:| --------------------:|
| shared $h(z)$  | 2     | 64.2             | 111.3       | -0.943          | -148                 |
| shared $h(z)$  | 3     | 55.4             | 96.5        | -0.946          | -128                 |
| shared $h(z)$  | 5     | 54.2             | 95.0        | -0.947          | -126                 |
| shared $h(z)$  | 7     | 54.2             | 95.0        | -0.947          | -126                 |
| shared $Nu(z)$ | 3     | 55.8             | 95.7        | -0.946          | -132                 |
| shared $Nu(z)$ | 5     | 54.6             | 94.1        | -0.948          | -129                 |
