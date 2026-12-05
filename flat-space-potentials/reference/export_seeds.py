"""Export just the spherical initial state from the reference zoo calculation."""
import argparse
from pathlib import Path
import subprocess
import tempfile


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path)
    cli.add_argument("folder", type=Path)
    args = cli.parse_args()
    text = args.source.read_text()
    code = text[text.index("#include <stdio.h>"):text.index("typedef struct {")]
    code += r'''
int main(int argc, char **argv) {
    if (argc != 2) return 1;
    int pot = atoi(argv[1]), n = 0;
    double dr, omega, *p, *v;
    relax_radial_seed(pot, pot == 4 ? 2.0 : 5.0, pot == 4 ? 5.0 : 7.0,
                      320.0, &n, &dr, &p, &v, &omega);
    printf("# omega=%.17g\n", omega);
    for (int i=0; i<n; i++) printf("%.17g %.17g %.17g\n",(i+.5)*dr,p[i],v[i]);
    free(p); free(v);
}
'''
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        (tmp / "radial.c").write_text(code)
        subprocess.run(["cc", "-O3", "radial.c", "-lm", "-o", "radial"], check=True, cwd=tmp)
        for name, pot in [("phi6", "4"), ("tmodel", "3")]:
            with (args.folder / f"seed-{name}.dat").open("x") as f:
                subprocess.run(["./radial", pot], cwd=tmp, stdout=f, check=True)


if __name__ == "__main__":
    main()
