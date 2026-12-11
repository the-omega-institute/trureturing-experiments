class Limits:
    def remaining_ns(self):
        wall=max(0,int((self.deadline-time.time())*1e9))
        if self.phase=='pilot':
            wall=min(wall,max(0,cpu.PILOT_CAP_NS-self.store.spent_ns('pilot')))
        return 0 if self.requested else wall

    def reason(self):
        if self.requested: return self.requested
        if time.time()>=self.deadline: return 'flight-clock'
        if self.phase=='pilot' and self.store.spent_ns('pilot')>=cpu.PILOT_CAP_NS:
            return 'pilot-evaluation-cap'
        if shutil.disk_usage(self.output).free<LOW_FREE: return 'low-free-space'
        return None
