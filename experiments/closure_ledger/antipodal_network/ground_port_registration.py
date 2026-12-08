"""Post-protocol diagnostic of the angular registration of transparent A."""
import json

import numpy as np

from . import ground_port as probe
from . import emitted_packet_profile as model


def angular_fluence(width, steps, bins=1024):
    modes = probe.spectrum(width,0.,3)
    # Integrate the trigonometric polynomial exactly in angle up to time quadrature.
    previous = None
    total = np.zeros(bins)
    previous_time = probe.strip.START
    # Transparent A has no effect on B. Get the reunion independently of offset.
    cutoff = json.loads((probe.OUT/"result.json").read_text())["runs"][
        "fine_k0" if (width,steps)==(40,32768) else f"uniform{width}_k0"]["reunion"]["eta"]
    def observe(t, v, ground):
        nonlocal previous, previous_time, total
        if previous_time >= cutoff:
            return
        flux = (1-v)*abs(np.fft.ifft(ground,n=bins)*bins)**2/(2*np.pi)
        if previous is not None:
            duration = min(t,cutoff)-previous_time
            end_flux = previous+(flux-previous)*(duration/(t-previous_time))
            total += duration*(previous+end_flux)/2
        previous, previous_time = flux,t
    model.propagate(steps,96,0,spectrum=modes,ground_observer=observe)
    i = total.argmax()
    # Between a maximum and its nearest sampled point, use the second
    # derivative bound of the reconstructed fluence polynomial.
    k = np.fft.fftfreq(bins)*bins
    curvature_bound = np.sum(k**2*abs(np.fft.fft(total)/bins))
    error = curvature_bound*(np.pi/bins)**2/2
    return dict(at_A=total[0], maximum_sampled=total[i],
                angular_upper_bound=total[i]+error, offset_rad=np.angle(np.exp(2j*np.pi*i/bins)))


if __name__=="__main__":
    rows = {str(w):angular_fluence(w,n) for w,n in ((8,16384),(40,32768))}
    (probe.OUT/"registration.json").write_text(json.dumps(rows,indent=2)+"\n")
