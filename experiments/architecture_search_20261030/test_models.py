"""Independent invariants for research algorithms and evaluation interchange."""
import ctypes
import subprocess
import tempfile
import unittest
from pathlib import Path
import numpy as np
from data import HERE, write_labels, read_labels
from models import compact, fit_parameters, hard_responsibilities, score_candidates, density_terms, calibrate_rejection
from advanced import TinyEncoder, dec_gradient


class ModelTests(unittest.TestCase):
    def test_sparse_propagation_retains_uncertainty(self):
        library=ctypes.CDLL(str(HERE/'bin/soft_propagation.so'))
        pointer=np.ctypeslib.ndpointer
        library.propagate.argtypes=[ctypes.c_int]*5+[
            pointer(np.int64,flags='C_CONTIGUOUS'),pointer(np.int32,flags='C_CONTIGUOUS'),
            pointer(np.float32,flags='C_CONTIGUOUS'),pointer(np.int32,flags='C_CONTIGUOUS'),
            pointer(np.uint8,flags='C_CONTIGUOUS'),ctypes.c_float,ctypes.c_float,
            pointer(np.int32,flags='C_CONTIGUOUS'),pointer(np.float32,flags='C_CONTIGUOUS')]
        offsets=np.array([0,3,3,3,3],np.int64)
        neighbors=np.array([1,2,3],np.int32)
        weights=np.ones(3,np.float32)
        initial=np.array([-1,0,1,2],np.int32)
        anchor=np.array([0,1,1,1],np.uint8)
        for width in (1,3):
            for threads in (1,4):
                output=np.empty(4,np.int32);confidence=np.empty(4,np.float32)
                steps=library.propagate(4,3,width,10,threads,offsets,neighbors,weights,initial,anchor,0.,.9,output,confidence)
                self.assertGreater(steps,0)
                self.assertEqual(output.tolist(),[-1,0,1,2])
                np.testing.assert_allclose(confidence,[1/3,1,1,1])

    def test_matched_leave_parent_out(self):
        rng=np.random.default_rng(42)
        x=rng.normal(size=(6,33)).astype(np.float32)
        lengths=np.array([7500,10000,12000,15000,20000,25000])
        noise=np.full(33,.2,np.float32)
        fragments=x[:,None,:]+rng.normal(scale=.1,size=(6,2,33)).astype(np.float32)
        flengths=np.stack((lengths//2,lengths-lengths//2),axis=1)
        labels=np.zeros(6,np.int32)
        data=dict(x=x,lengths=lengths,parents=np.arange(6),fragments=fragments,fragment_lengths=flengths)
        mean,variance,_,_=fit_parameters(x,lengths,hard_responsibilities(labels),noise)
        cutoff,_=calibrate_rejection(data,labels,mean,variance,dict(matched_loo_variance=True),noise)
        expected=[]
        for parent in range(6):
            keep=np.arange(6)!=parent
            m,v,_,_=fit_parameters(x[keep],lengths[keep],hard_responsibilities(labels[keep]),noise)
            values=score_candidates(fragments[parent],flengths[parent],np.zeros((2,1),np.int32),m,v,noise)
            expected.extend(values[:,0])
        self.assertAlmostEqual(cutoff,float(np.quantile(expected,.01)),places=4)

    def test_vote_counts_partitions_not_contigs(self):
        from ensemble import vote_candidates
        lengths=np.array([100000,100000,1500,1500,1500])
        partitions=[np.array([0,0,0,-1,-1]),np.array([8,8,8,8,-1]),np.array([3,3,3,-1,3])]
        candidates=[np.array([0,1,2])]
        result=vote_candidates(candidates,partitions,lengths,.25)
        self.assertEqual(result[0].tolist(),[0,1,2])
        # A short contig supported by only one partition cannot enter via its
        # presence in several similar candidate bins from that partition.

    def test_block_density_against_scipy(self):
        from scipy.stats import multivariate_normal,multivariate_t
        from block_model import score
        mean=np.array([[.2,-.1]],np.float32)
        covariance=np.array([[2.,.4],[.4,1.]])
        eigen,basis=np.linalg.eigh(covariance)
        model=[(mean,basis[None],eigen[None])]
        query=np.array([[.8,.5],[2.,-1.]],np.float32)
        lengths=np.array([1000.,10000.])
        for student in (False,True):
            actual=score([query],lengths,np.zeros((2,1),np.int32),model,student)[:,0]/8
            expected=[]
            for row,length in zip(query,lengths):
                variance=covariance+np.eye(2)*2500/length
                expected.append(multivariate_t.logpdf(row,mean[0],variance*.5,df=4) if student
                                else multivariate_normal.logpdf(row,mean[0],variance))
            difference=actual-np.array(expected)
            np.testing.assert_allclose(difference,np.repeat(difference[0],2),atol=1e-6)

    def test_student_predictive_density(self):
        from scipy.stats import t
        residual=np.array([0.,1.,10.])
        variance=np.array([1.,2.,3.])
        actual=density_terms(residual,variance,4.)
        expected=t.logpdf(residual,df=4.,scale=np.sqrt(variance*.5))
        # The only omitted term must be constant across observations and bins.
        np.testing.assert_allclose(actual-expected,np.repeat(actual[0]-expected[0],3))
        np.testing.assert_allclose(density_terms(residual,variance,1e8),density_terms(residual,variance),rtol=1e-5,atol=1e-7)

    def test_evaluator_roundtrip(self):
        with tempfile.TemporaryDirectory() as temporary:
            p = Path(temporary)
            names = np.array(['c1','c2','c3','c4'])
            lengths = np.array([120000,110000,100000,100000])
            write_labels(p/'members.tsv', names, lengths, np.array([7,7,12,12]))
            (p/'gold.tsv').write_text('@Version:0.9.1\n@SampleID:test\n@@SEQUENCEID\tBINID\tTAXID\t_LENGTH\n'
                                      'c1\tg1\t0\t120000\nc2\tg1\t0\t110000\nc3\tg2\t0\t100000\nc4\tg2\t0\t100000\n')
            result = subprocess.check_output([str(HERE/'bin/rabbitbin-baseline'),'amber','--gold',str(p/'gold.tsv'),
                         '--members',str(p/'members.tsv'),'--min-bin-size','200000','--quiet'],text=True)
            self.assertIn('HQ (comp>0.90,pur>0.95): 2', result)
            self.assertEqual(read_labels(p/'members.tsv',names).tolist(),[0,0,1,1])

    def test_means_and_length_noise(self):
        x = np.array([[0.,1.],[2.,1.],[10.,10.]],np.float32)
        lengths = np.array([2500.,7500.,2500.])
        r = hard_responsibilities(np.array([0,0,1]))
        mean, variance, mass, count = fit_parameters(x,lengths,r,np.array([1.,1.]))
        np.testing.assert_allclose(mean[0],[1.5,1.])
        self.assertTrue(np.all(variance > 0))
        means = np.array([[0.,0.],[4.,4.]],np.float32)
        query = np.array([[1.,1.],[1.,1.]],np.float32)
        score = score_candidates(query,np.array([1000.,10000.]),np.array([[0,1],[0,1]]),
                                 means,np.ones((2,2)),np.ones(2))
        self.assertGreater(score[1,0]-score[1,1],score[0,0]-score[0,1])

    def test_compact_keeps_proto_structure(self):
        actual = compact(np.array([9,9,31,-1]),np.array([100000,100000,20000,1000]),20000)
        self.assertEqual(actual.tolist(),[0,0,1,-1])

    def test_marker_self_is_not_conflict(self):
        x = np.ones((1,33),np.float32)
        means = np.ones((2,33),np.float32)
        kwargs = dict(x=x,lengths=np.array([2500]),c=np.array([[0,1]]),mean=means,intrinsic=means,
                      noise=np.ones(33),marker_counts=np.ones((2,1)),markers=np.ones((1,1)),labels=np.array([0]))
        score = score_candidates(**kwargs)
        self.assertAlmostEqual(float(score[0,0]-score[0,1]),20.,places=4)

    def test_encoder_gradient(self):
        model=TinyEncoder(3,hidden=4,latent=2)
        x=np.array([[.1,.2,.4],[.3,-.2,.1]],np.float32)
        target=x[::-1].copy()
        gradient,_=model.gradient(x,target)
        original=float(model.p['w1'][1,2])
        eps=.001
        model.p['w1'][1,2]=original+eps
        _,plus=model.gradient(x,target)
        model.p['w1'][1,2]=original-eps
        _,minus=model.gradient(x,target)
        self.assertAlmostEqual(float(gradient['w1'][1,2]),(plus-minus)/(2*eps),places=4)

    def test_dec_stopped_target_gradient(self):
        z=np.array([[.1,.5],[.4,-.3]],np.float32)
        centers=np.array([[0.,0.],[1.,1.],[-.5,.2]],np.float32)
        frequency=np.array([.7,.8,.5],np.float32)
        gradient,_,q,_=dec_gradient(z,centers,frequency)
        target=q*q/frequency
        target/=target.sum(axis=1,keepdims=True)
        def loss(value):
            distance=np.sum((value[:,None]-centers)**2,axis=2)
            density=1/(1+distance)
            posterior=density/density.sum(axis=1,keepdims=True)
            return np.mean(np.sum(target*(np.log(target)-np.log(posterior)),axis=1))
        plus,minus=z.copy(),z.copy()
        plus[0,1]+=.001
        minus[0,1]-=.001
        self.assertAlmostEqual(float(gradient[0,1]),float(loss(plus)-loss(minus))/.002,places=4)


if __name__ == '__main__':
    unittest.main()
